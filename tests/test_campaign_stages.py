"""Regression checks for canonical preparation and simulation reduction."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest


from campaign.config import load_config  # noqa: E402

P, N_DESIGN, N_SCORE = 6, 32, 8

CONFIG = """
root: .
out: ./artifacts
pool:
  n_design: {n_design}
  n_score: {n_score}
  seed: 7
simulate:
  tag: test_tag
  pool_root: {pool_root}
corpus:
  exclude_targets: []
  precomposed: {{}}
mechanism:
  arms:
    only_arm: only_arm
"""


def _write_config(root: Path, *, n_design=N_DESIGN) -> Path:
    path = root / "campaign.yaml"
    path.write_text(CONFIG.format(n_design=n_design, n_score=N_SCORE,
                                  pool_root=root / "sims"))
    return path


def _tiny_prior():
    from campaign.prior import Prior

    rng = np.random.default_rng(0)
    A = rng.normal(size=(P, P)) * 0.2
    return Prior(names=tuple(f"k{i}" for i in range(P)),
                 mu_0=np.linspace(-1.0, 1.0, P),
                 L_sigma_1=np.linalg.cholesky(A @ A.T + np.eye(P)),
                 omega_0=np.full(P, 0.4), L_R=np.eye(P))


def _prior_meta() -> dict:
    """What the pool stage reads off stage 0, which is more than a fingerprint."""
    return {"fingerprint": "priorfp", "omega_0_sha": "omegasha",
            "R_bp_sha": "rbpsha", "n_params": P}


@pytest.fixture
def campaign(tmp_path, monkeypatch):
    """A config, and a prior artifact for the stages that read one."""
    from campaign.artifacts import write_meta
    from campaign.prior import save_prior

    cfg = load_config(_write_config(tmp_path))
    prior_dir = cfg.out / "prior"
    prior_dir.mkdir(parents=True)
    save_prior(prior_dir / "prior.npz", _tiny_prior())
    write_meta(cfg, "prior", _prior_meta())

    from campaign.stages import prior as prior_stage
    monkeypatch.setattr(prior_stage, "load", lambda _c: _tiny_prior())
    return cfg


def test_unknown_sensitivity_exclusion_is_refused():
    from dataclasses import replace
    from campaign.stages import corpus as corpus_stage

    cfg = load_config(Path("campaign/campaign.yaml"))
    cfg = replace(cfg, corpus={**cfg.corpus,
                               "exclude_targets": ["misspelled_target"]})
    with pytest.raises(SystemExit, match="no live target"):
        corpus_stage.build(cfg)


def test_sensitivity_exclusion_is_written_to_corpus_metadata(tmp_path):
    from dataclasses import replace
    from campaign.stages import corpus as corpus_stage

    cfg = load_config(Path("campaign/campaign.yaml"))
    cfg = replace(
        cfg,
        out=tmp_path / "audit",
        corpus={**cfg.corpus, "exclude_targets": ["stromal_fraction"]},
    )
    corpus_stage.run(cfg)

    meta = json.loads((cfg.out / "corpus" / "meta.json").read_text())
    assert meta["excluded_targets"] == ["stromal_fraction"]
    assert meta["n_targets"] == 36
    assert meta["n_rows"] == 92
    assert meta["n_cohorts"] == 20
    assert meta["n_registered_cohorts"] == 27


def test_the_pool_fingerprints_the_rows_it_drew_not_the_prior(tmp_path,
                                                              monkeypatch):
    """The prior's fingerprint does not move when n_design does.

    simulate, reduce and train all record ``stage:pool``, so a pool redrawn at
    twice the size under the prior's fingerprint left all three reading
    'skip: current' against chunks for a pool that no longer existed. Every
    array the right shape, every value plausible, the surrogate trained on half
    a design and nothing anywhere to see.
    """
    from campaign.stages import pool as pool_stage
    from campaign.stages import prior as prior_stage
    from campaign.artifacts import read_meta, write_meta

    monkeypatch.setattr(prior_stage, "load", lambda _c: _tiny_prior())

    def fingerprint_at(n_design):
        cfg = load_config(_write_config(tmp_path, n_design=n_design))
        (cfg.out / "prior").mkdir(parents=True, exist_ok=True)
        write_meta(cfg, "prior", _prior_meta())
        pool_stage.run(cfg)
        return read_meta(cfg, "pool")["fingerprint"]

    small = fingerprint_at(N_DESIGN)
    again = fingerprint_at(N_DESIGN)
    big = fingerprint_at(N_DESIGN * 2)

    assert small == again, "the same design must fingerprint the same"
    assert small != big, (
        "a pool drawn at twice the size kept its fingerprint, so every stage "
        "reading stage:pool would skip against the wrong chunks")


def test_the_pool_round_trips_through_csv_in_log_units(campaign):
    """theta.csv is natural units for the simulator and log for everyone else,
    and the CSV reader owns the conversion. Training on the natural column cost a
    campaign: median R2 0.66 against 0.94, with x_sd spanning 0.0 to 2.4e8."""
    from campaign.stages import pool as pool_stage
    from campaign.pool_io import read_pool

    pool_stage.run(campaign)
    log_theta, names, idx = read_pool(campaign.out / "pool" / "theta.csv")

    assert log_theta.shape == (N_DESIGN + N_SCORE, P)
    assert names == _tiny_prior().names
    assert np.array_equal(idx, np.arange(N_DESIGN + N_SCORE))
    # log units: a natural draw is positive, so its log straddles zero
    assert (log_theta < 0).any() and np.isfinite(log_theta).all()


def test_a_surplus_of_draws_is_not_a_shortage_of_them():
    """Reducing 74240 rows against 73728 reported '0 draws absent' and advised
    --allow-incomplete, which would have accepted 512 duplicated draws. A smoke
    run and the full array had shared a tag."""
    pd = pytest.importorskip("pandas")
    from reduce.reduce_species import check_complete

    ok = pd.Series(range(10))
    check_complete("arm", ok, 10)                      # exact: silent

    dup = pd.Series(list(range(10)) + [0, 1])
    with pytest.raises(SystemExit, match="duplicated draws"):
        check_complete("arm", dup, 10)

    # ...and --allow-incomplete does NOT cover it, because a draw counted twice
    # reweights the training set rather than shortening it
    with pytest.raises(SystemExit, match="duplicated draws"):
        check_complete("arm", dup, 10, allow_incomplete=True)


def test_a_gap_names_the_absent_draws_and_can_be_accepted_deliberately():
    """The opposite fault: a held or failed array task, which leaves no trace
    but a shorter table."""
    pd = pytest.importorskip("pandas")
    from reduce.reduce_species import check_complete

    short = pd.Series([0, 1, 2, 5, 6])
    with pytest.raises(SystemExit, match="2 draws absent"):
        check_complete("arm", short, 7)
    check_complete("arm", short, 7, allow_incomplete=True)     # deliberate


def test_canonical_corpus_preserves_patient_sharing():
    """Preparation keeps cohort dependence even when a fit does not model it."""
    from campaign.stages.corpus import build

    corpus, _, _ = build(load_config(Path('campaign/campaign.yaml')))
    assert len(corpus.targets) == 37
    assert len(corpus.rows) == 93
    block = next(b for b in corpus.cohorts.blocks
                 if b.block_id == 'freed_pastor2021_cd8')
    assert block.overlap('freed_pastor2021_cd8_terminal',
                         'freed_pastor2021_cd8_tpex') == 8


@pytest.mark.parametrize('stage', ['train', 'gate', 'mechanism', 'problem',
                                   'basis', 'fit', 'emit'])
def test_retired_inference_stages_are_refused(stage):
    from campaign.run import main

    with pytest.raises(SystemExit, match=f"unknown stage {stage!r}"):
        main([stage, '--replan'])
