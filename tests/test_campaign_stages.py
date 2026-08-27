"""The campaign's silent-skip failures, pinned.

Every test here is a bug that shipped on 2026-08-17 and that had no symptom: a
rung reported current when it was not, a gate that did not apply on the second
attempt, a surplus reported as a shortage. None of them raises anything on its
own, and all of them end in a posterior that is merely uninformative -- which
costs a campaign to discover.

The rule these earn their place under is vpop's: a test asserts an invariant
that has a reason to be true and could fail for a reason we have actually seen.
These are the second half of that sentence.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("vpop")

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
surrogate:
  min_r2: {min_r2}
  reject_below: [4, 6]
  reject_above: [5]
  max_epochs: 5
corpus:
  exclude_targets: []
  precomposed: {{}}
mechanism:
  gate: false
  population_target: source
  measurement:
    active_fields: [assay_modality]
    references:
      assay_modality: mihc
    weights:
      assay_modality: 1.0
  arms:
    only_arm: only_arm
fit:
  n_cloud: 8
  n_boot: 8
  n_diff: 4
  basis_rank: 2
  u_basis_rank: 2
  chains: 1
  jitter: 0.5
  warmup: 2
  samples: 2
  seed: 0
  max_doublings: 3
  pin_discrepancy: false
gate:
  hidden: [8]
  max_epochs: 5
prior:
  tau_s: 0.3
  tau_u: 0.3
  tau_gamma: 0.29
  tau_eta: 0.0
emit:
  n_patients: 4
  draws: 2
  gate: none
  seed: 0
  show: []
"""


def _write_config(root: Path, *, n_design=N_DESIGN, min_r2=0.9) -> Path:
    path = root / "campaign.yaml"
    path.write_text(CONFIG.format(n_design=n_design, n_score=N_SCORE,
                                  min_r2=min_r2, pool_root=root / "sims"))
    return path


def _tiny_prior():
    from vpop.prior import Prior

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
    from vpop.ladder import write_meta
    from vpop.prior import save_prior

    cfg = load_config(_write_config(tmp_path))
    prior_dir = cfg.out / "prior"
    prior_dir.mkdir(parents=True)
    save_prior(prior_dir / "prior.npz", _tiny_prior())
    write_meta(cfg, "prior", _prior_meta())

    from campaign.stages import prior as prior_stage
    monkeypatch.setattr(prior_stage, "load", lambda _c: _tiny_prior())
    return cfg


def test_the_population_target_decides_the_problem_screens(tmp_path):
    """Diagnosed patients are parameterized directly, not selected twice.

    An explicit all-None mapping replaces the surrogate's gate. Bare None has
    the opposite meaning in vpop: use that gate. Keeping this distinction at
    the campaign boundary prevents V and the reloaded likelihood from drifting
    onto different populations.
    """
    from dataclasses import replace
    from campaign.stages.problem import _screens

    source = load_config(_write_config(tmp_path))
    cohorts = {"study_a": (), "study_b": ()}
    assert source.population_target == "source"
    assert _screens(source, cohorts) is None

    diagnosed = replace(
        source,
        mechanism={**source.mechanism, "population_target": "diagnosed"})
    assert diagnosed.population_target == "diagnosed"
    assert _screens(diagnosed, cohorts) == {"study_a": None, "study_b": None}


def test_the_paper_campaign_targets_diagnosed_patients_directly():
    cfg = load_config(Path("campaign/campaign.yaml"))
    assert cfg.population_target == "diagnosed"
    assert cfg.emit["gate"] == "none"


def test_the_paper_measurement_design_is_declared_and_audited():
    """Context migration changes a visible design, never a silent fit input."""
    from vpop.corpus import (GammaSpec, audit_gamma_design,
                             build_gamma_design)
    from campaign.stages import corpus as corpus_stage

    cfg = load_config(Path("campaign/campaign.yaml"))
    corpus, _readouts, _aux = corpus_stage.build(cfg)
    declared = cfg.mechanism["measurement"]
    spec = GammaSpec(
        active_fields=tuple(declared["active_fields"]),
        references=dict(declared["references"]),
        weights=dict(declared["weights"]),
    )
    audit = audit_gamma_design(build_gamma_design(corpus.targets, spec))

    assert len(corpus.targets) == 38
    assert len(corpus.rows) == 95
    assert audit["n_columns"] == 12
    assert audit["rank"] == 8
    assert audit["reference_support"] == {
        "assay_modality": 23,
        "specimen_material": 28,
        "preservation": 27,
    }
    freed = [t for t in corpus.targets
             if t.target_id in {
                 "cd8_terminal_exhausted_fraction_freedpastor2021",
                 "cd8_tpex_fraction_freedpastor2021",
             }]
    assert len(freed) == 2
    assert {t.cohort_id for t in freed} == {
        "freed_pastor2021_cd8_terminal",
        "freed_pastor2021_cd8_tpex",
    }
    block = next(b for b in corpus.cohorts.blocks
                 if b.block_id == "freed_pastor2021_cd8")
    assert block.overlap(
        "freed_pastor2021_cd8_terminal",
        "freed_pastor2021_cd8_tpex",
    ) == 8
    assert all(not targets for targets in audit["unknown_targets"].values())
    assert not audit["has_constant_direction"]
    assert cfg.prior["tau_gamma"] == pytest.approx(0.29)


def test_the_exploratory_campaign_only_overrides_its_short_run():
    full = load_config(Path("campaign/campaign.yaml"))
    short = load_config(Path("campaign/exploratory-diagnosed.yaml"))

    assert short.population_target == "diagnosed"
    assert short.fit["basis_rank"] == full.fit["basis_rank"]
    assert short.fit["u_basis_rank"] == full.fit["u_basis_rank"]
    assert short.fit["chains"] == 2
    assert short.fit["warmup"] == short.fit["samples"] == 300
    assert short.simulate["tag"] != full.simulate["tag"]
    assert short.out != full.out
    assert short.out.name == "campaign_exploratory_direct_discrepancy_2026-08"


def test_the_source_audit_campaign_preserves_earlier_checkpoints():
    full = load_config(Path("campaign/campaign.yaml"))
    audited = load_config(Path("campaign/exploratory-source-audit.yaml"))

    assert audited.population_target == "diagnosed"
    assert audited.simulate["tag"] == "vpop_reduced_diagnosed_2026_08a"
    assert audited.fit["basis_rank"] == full.fit["basis_rank"]
    assert audited.fit["u_basis_rank"] == full.fit["u_basis_rank"]
    assert audited.fit["chains"] == 2
    assert audited.fit["warmup"] == audited.fit["samples"] == 300
    assert audited.out.name == "campaign_exploratory_source_audit_2026-08"
    assert audited.out != load_config(Path("campaign/exploratory-diagnosed.yaml")).out


def test_the_source_audit_long_campaign_has_the_full_sampling_budget():
    full = load_config(Path("campaign/campaign.yaml"))
    long = load_config(Path("campaign/exploratory-source-audit-long.yaml"))

    assert long.population_target == "diagnosed"
    assert long.simulate["tag"] == "vpop_reduced_diagnosed_2026_08a"
    assert long.fit["basis_rank"] == full.fit["basis_rank"]
    assert long.fit["u_basis_rank"] == full.fit["u_basis_rank"]
    assert long.fit["chains"] == 4
    assert long.fit["warmup"] == long.fit["samples"] == 1000
    assert long.out.name == "campaign_exploratory_source_audit_long_2026-08"
    assert long.out != load_config(Path("campaign/exploratory-source-audit.yaml")).out


@pytest.mark.parametrize(
    ("filename", "excluded", "out_name"),
    [
        ("exploratory-freeze-audit-no-mdsc.yaml",
         {"mdsc_density_baseline"},
         "campaign_exploratory_freeze_audit_no_mdsc_2026-08"),
        ("exploratory-freeze-audit-no-li-cd8.yaml",
         {"cd8_pct_baseline_li2022"},
         "campaign_exploratory_freeze_audit_no_li_cd8_2026-08"),
        ("exploratory-freeze-audit-no-mdsc-li-cd8.yaml",
         {"mdsc_density_baseline", "cd8_pct_baseline_li2022"},
         "campaign_exploratory_freeze_audit_no_mdsc_li_cd8_2026-08"),
    ],
)
def test_freeze_audit_campaigns_only_exclude_declared_targets(
        filename, excluded, out_name):
    from campaign.stages import corpus as corpus_stage

    primary = load_config(Path("campaign/exploratory-source-audit-long.yaml"))
    audit = load_config(Path("campaign") / filename)
    built, _readouts, _aux = corpus_stage.build(audit)

    assert set(audit.corpus["exclude_targets"]) == excluded
    assert {t.target_id for t in built.targets}.isdisjoint(excluded)
    assert len(built.targets) == 38 - len(excluded)
    expected_rows = 95 - (2 if "mdsc_density_baseline" in excluded else 0)
    expected_rows -= 3 if "cd8_pct_baseline_li2022" in excluded else 0
    assert len(built.rows) == expected_rows
    assert audit.fit == primary.fit
    assert audit.simulate == primary.simulate
    assert audit.out.name == out_name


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

    cfg = load_config(Path("campaign/exploratory-freeze-audit-no-mdsc.yaml"))
    cfg = replace(cfg, out=tmp_path / "audit")
    corpus_stage.run(cfg)

    meta = json.loads((cfg.out / "corpus" / "meta.json").read_text())
    assert meta["excluded_targets"] == ["mdsc_density_baseline"]
    assert meta["n_targets"] == 37
    assert meta["n_rows"] == 93


def test_the_pinned_discrepancy_campaign_only_changes_the_fit_layer():
    full = load_config(Path("campaign/campaign.yaml"))
    pinned = load_config(
        Path("campaign/exploratory-pinned-discrepancy.yaml"))

    assert full.fit["pin_discrepancy"] is False
    assert pinned.fit["pin_discrepancy"] is True
    assert pinned.fit["chains"] == 2
    assert pinned.fit["warmup"] == pinned.fit["samples"] == 300
    assert pinned.simulate == full.simulate | {
        "tag": "vpop_reduced_diagnosed_2026_08a"
    }
    assert pinned.out != full.out
    assert pinned.out.name == (
        "campaign_exploratory_pinned_direct_discrepancy_2026-08")


def test_diagnosed_fit_submission_builds_one_shared_metric_first(tmp_path):
    from dataclasses import replace
    from campaign.stages.fit import _fit_command

    source = load_config(_write_config(tmp_path))
    diagnosed = replace(
        source,
        mechanism={**source.mechanism, "population_target": "diagnosed"})

    assert "--metric" in _fit_command(source, 2, [0, 1])
    command = _fit_command(diagnosed, 2, [0, 1])
    assert "fit_metric.sbatch" in command
    assert "--dependency=afterok:$m" in command
    assert "dense Laplace G^-1" in command
    assert "every chain reads that same matrix" in command


def test_study_mapping_reads_the_explicit_registry_source_tag():
    from campaign.stages.problem import study_of_cohort
    from vpop.corpus import CohortRegistry

    registry = CohortRegistry.model_validate({
        "cohorts": [
            {"cohort_id": "renamed_baseline", "description": "d",
             "scenarios": ["s"], "n_c": 4, "source_tag": "Paper2026"},
            {"cohort_id": "unrelated_name", "description": "d",
             "scenarios": ["s"], "n_c": 5, "source_tag": "Paper2026"},
        ],
        "blocks": [],
    })

    assert study_of_cohort(
        registry, {"renamed_baseline", "unrelated_name"}) == {
            "renamed_baseline": "Paper2026",
            "unrelated_name": "Paper2026",
        }


def test_a_shared_metric_is_accepted_only_for_its_recorded_fit(tmp_path,
                                                               monkeypatch):
    from campaign.stages import fit as fit_stage

    expected = {"version": 1, "sites": [{"name": "mu_c", "shape": [2]}]}
    monkeypatch.setattr(
        fit_stage, "_metric_provenance", lambda _cfg, _spec: expected)
    path = tmp_path / "metric.npz"
    matrix = np.eye(2)
    np.savez(path, inv_metric=matrix,
             provenance=json.dumps(expected, sort_keys=True))
    np.testing.assert_array_equal(
        fit_stage._load_metric(object(), object(), path), matrix)

    stale = {**expected, "sites": [{"name": "mu_c", "shape": [3]}]}
    np.savez(path, inv_metric=matrix,
             provenance=json.dumps(stale, sort_keys=True))
    with pytest.raises(SystemExit, match="different fit inputs"):
        fit_stage._load_metric(object(), object(), path)


def test_metric_carries_the_provenance_checked_combine_view(tmp_path,
                                                            monkeypatch):
    """Combining chains must not need to reconstruct the mechanism problem."""
    from types import SimpleNamespace
    from campaign.stages import fit as fit_stage

    prior = _tiny_prior()
    centred = np.eye(P) - np.ones((P, P)) / P
    B = np.linalg.qr(centred[:, :2])[0][:, :2]
    spec = prior.for_fit(
        tau_s=0.3, tau_u=0.2, tau_gamma=0.1,
        tau_beta=0.0, n_beta=0, dim_gamma=0,
        log_R_0=np.zeros(0), sigma_R=np.zeros(0),
        pin_discrepancy=False, pin_aux=False, log_R_low=None,
        mu_basis=B, u_basis=B)
    parts = {
        "B": B, "B_u": B, "names": prior.names,
        "trunc": [np.eye(2)],
        "trunc_mu": [np.eye(2) * 0.6],
        "trunc_u": [np.eye(2) * 0.4],
        "cov": SimpleNamespace(V=[np.eye(2) * 4.0]),
    }
    fingerprints = {"problem": "problem-fp", "basis": "basis-fp"}
    hashes = {"prior": "prior-fp", "fit": "fit-fp"}
    monkeypatch.setattr(
        fit_stage, "read_meta",
        lambda _cfg, stage: {"fingerprint": fingerprints[stage]})
    monkeypatch.setattr(
        fit_stage, "sha256_config", lambda _cfg, section: hashes[section])

    path = tmp_path / "metric.npz"
    np.savez(path, inv_metric=np.eye(5), provenance="unused",
             **fit_stage._combine_context(
                 object(), spec, [np.zeros(2)], parts))
    got = fit_stage._load_combine_context(object(), path)

    assert got["sites"] == ["mu_c", "s", "u_c"]
    assert got["names"] == list(prior.names)
    assert got["rows"] == 2
    assert got["basis_rank"] == got["u_basis_rank"] == 2
    np.testing.assert_allclose(got["prior"].L_sigma_1, prior.L_sigma_1)
    np.testing.assert_allclose(got["B"], B)
    np.testing.assert_allclose(got["B_u"], B)

    hashes["fit"] = "another-fit"
    with pytest.raises(SystemExit, match="different fit"):
        fit_stage._load_combine_context(object(), path)


def test_combine_refuses_a_metric_without_its_saved_view(tmp_path):
    from campaign.stages.fit import _load_combine_context

    path = tmp_path / "metric.npz"
    np.savez(path, inv_metric=np.eye(2), provenance="old")
    with pytest.raises(SystemExit, match="predates the post-processing context"):
        _load_combine_context(object(), path)


def test_diagnosed_fit_refuses_a_reloaded_gated_problem(tmp_path):
    from dataclasses import replace
    from types import SimpleNamespace
    from campaign.stages.fit import _validate_population_target

    source = load_config(_write_config(tmp_path))
    diagnosed = replace(
        source,
        mechanism={**source.mechanism, "population_target": "diagnosed"})
    cohorts = {"study_a": (), "study_b": ()}

    _validate_population_target(
        diagnosed,
        SimpleNamespace(specs_by_cohort=cohorts,
                        screens={"study_a": None, "study_b": None}))
    with pytest.raises(SystemExit, match="Refusing to select numpyro"):
        _validate_population_target(
            diagnosed, SimpleNamespace(specs_by_cohort=cohorts, screens=None))
    with pytest.raises(SystemExit, match="Refusing to select numpyro"):
        _validate_population_target(
            diagnosed,
            SimpleNamespace(specs_by_cohort=cohorts,
                            screens={"study_a": None, "study_b": lambda x: x}))


# ----------------------------------------------------------------- stage 1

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
    from vpop.ladder import read_meta, write_meta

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


def test_the_pool_round_trips_through_vpop_in_log_units(campaign):
    """theta.csv is natural units for the simulator and log for everyone else,
    and the conversion is vpop's. Training on the natural column cost a
    campaign: median R2 0.66 against 0.94, with x_sd spanning 0.0 to 2.4e8."""
    from campaign.stages import pool as pool_stage
    from vpop.pool import read_pool

    pool_stage.run(campaign)
    log_theta, names, idx = read_pool(campaign.out / "pool" / "theta.csv")

    assert log_theta.shape == (N_DESIGN + N_SCORE, P)
    assert names == _tiny_prior().names
    assert np.array_equal(idx, np.arange(N_DESIGN + N_SCORE))
    # log units: a natural draw is positive, so its log straddles zero
    assert (log_theta < 0).any() and np.isfinite(log_theta).all()


# ----------------------------------------------------------------- stage 3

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


# ----------------------------------------------------------------- stage 5

def _reduced_table(path: Path, n_rows: int, n_targets: int = 2):
    pd = pytest.importorskip("pandas")
    rng = np.random.default_rng(1)
    cols = {"sample_index": np.arange(n_rows),
            "status": np.zeros(n_rows, dtype=int)}
    for j in range(n_targets):
        cols[f"sp:s{j}@30"] = rng.lognormal(size=n_rows)
    pd.DataFrame(cols).to_parquet(path, index=False)


def _prepare_train(campaign):
    """A pool, a reduce meta, and one arm's reduced table."""
    from campaign.stages import pool as pool_stage
    from vpop.ladder import write_meta

    pool_stage.run(campaign)
    write_meta(campaign, "reduce", {"fingerprint": "reducefp"})
    reduced = campaign.out / "reduced"
    reduced.mkdir(parents=True, exist_ok=True)
    _reduced_table(reduced / "train_only_arm.parquet", N_DESIGN + N_SCORE)


class _Stub:
    """A trained arm that scores far below any gate, without paying to train."""

    scores = {"species_independent": {"r2": [0.1, 0.2]},
              "species_operating": {"r2": [0.1, 0.2]},
              "species_hedge": {"r2": [0.05, 0.1]},
              "status_independent": {"balanced_accuracy": 0.3},
              "n_train": 10, "n_train_species": 4, "epochs": 1,
              "epochs_status": 1, "status_codes": [0]}
    reject_codes = ()


def test_train_refuses_to_gate_an_arm_that_has_not_been_trained(campaign):
    """The arms train one per array task, so the rung that gates them has to
    check they all landed. Gating four of five would apply min_r2 to a campaign
    that does not exist yet and record the rung as done."""
    from vpop.ladder import Barrier
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    with pytest.raises(Barrier, match="1 of 1 arms have no score yet"):
        train_stage.run(campaign)
    assert not (campaign.out / "train" / "meta.json").exists()


def test_a_refused_surrogate_does_not_leave_a_current_artifact(campaign,
                                                               monkeypatch):
    """write_meta ran before the gate, so a failed climb wrote the meta.json
    that makes a rung current and the NEXT climb printed 'train  skip: current'
    over a surrogate it had just refused -- then handed it to mechanism. A gate
    the second attempt does not apply is not a gate.
    """
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    monkeypatch.setattr("vpop.surrogate.train.train_arm",
                        lambda *a, **k: _Stub())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    train_stage.train_one(campaign, "only_arm")          # the array task
    with pytest.raises(SystemExit, match="does not clear the gate"):
        train_stage.run(campaign)                        # the gate

    assert not (campaign.out / "train" / "meta.json").exists(), (
        "a refused surrogate left a meta.json, so the next climb skips the "
        "gate entirely")
    # ...but the scores are kept, since they are how you decide what to do
    scores = json.loads((campaign.out / "train" / "scores.json").read_text())
    assert scores["only_arm"]["species_r2_median"] == pytest.approx(0.15)


def test_an_array_task_resolves_its_arm_from_the_same_list_the_gate_reads(
        campaign, monkeypatch):
    """The task gets a NUMBER from slurm and the gate reads NAMES off the
    reduce. If those two orderings ever disagreed, an arm would be trained under
    another arm's name and the checkpoint would be read for the wrong scenario
    -- with every shape right, since the arms share a parameter vector."""
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    monkeypatch.setattr("vpop.surrogate.train.train_arm",
                        lambda *a, **k: _Stub())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    cfgfile = campaign.root / "campaign.yaml"
    train_stage.main(["--config", str(cfgfile), "--index", "0"])
    assert (campaign.out / "train" / "score_only_arm.json").exists()

    with pytest.raises(SystemExit, match="--index 5 against 1 arms"):
        train_stage.main(["--config", str(cfgfile), "--index", "5"])
    with pytest.raises(SystemExit, match="unknown arm"):
        train_stage.main(["--config", str(cfgfile), "--arm", "nope"])


def test_a_surrogate_that_clears_the_gate_records_the_rung(campaign, monkeypatch):
    """The PASSING path, which nothing exercised.

    Every earlier test here stops at a refusal, and a refusal raises before
    write_meta -- so a NameError sitting in the success branch survived a full
    test run and only surfaced on the cluster, after five arms had trained.
    """
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage
    from vpop.ladder import read_meta

    _prepare_train(campaign)

    class _Good(_Stub):
        scores = dict(_Stub.scores,
                      species_operating={"r2": [0.97, 0.95]},
                      species_hedge={"r2": [0.88, 0.86]},
                      species_independent={"r2": [0.92, 0.90]})
        reject_codes = (4, 5)

    monkeypatch.setattr("vpop.surrogate.train.train_arm", lambda *a, **k: _Good())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    train_stage.train_one(campaign, "only_arm")
    train_stage.run(campaign)

    meta = read_meta(campaign, "train")
    assert meta["arms"] == ["only_arm"]
    assert meta["reject_codes"] == [4, 5]
    # gated on the operating point, not the blend: 0.96 rather than 0.91
    assert meta["gated_on"] == "operating"
    assert meta["scores"]["only_arm"]["species_r2_median"] == pytest.approx(0.96)
    assert meta["fingerprint"] and len(meta["fingerprint"]) == 16


def test_a_run_the_solver_lost_is_enrolled_and_an_unsided_code_is_refused(tmp_path):
    """The gate's labels, where the campaign's own claim about them lives.

    Selection happens at initialisation, before any integration, so a draw the
    integrator later lost was ENROLLED. Folded in with the rejections instead,
    eq:elig weights the population by whether our ODE converged -- which names
    no population and biases the widths down, with every number finite.

    And a rejection whose side nobody can name is refused rather than assigned
    one. `STATUS_INIT_REJECTED` (3) is the hook's unrecognised-reason code; put
    quietly on the lower end it would fit that end against draws that may have
    failed at the upper one, and the window would come back plausible.
    """
    import numpy as np
    import pytest

    from campaign.config import load_config
    from campaign.stages.gate import sides
    from vpop.surrogate.train import ABOVE, BELOW, INSIDE

    cfg = load_config(_write_config(tmp_path))
    got = sides(cfg, [0, 1, 2, 4, 5, 6])
    assert list(got) == [INSIDE, INSIDE, INSIDE, BELOW, ABOVE, BELOW]

    with pytest.raises(SystemExit, match="in neither reject_below"):
        sides(cfg, [0, 3, 4, 5])


# ----------------------------------------------------------------- stage 9

def test_the_production_fit_hands_the_pre_truncation_factor_to_the_sampler():
    """eq:mucond draws its observation noise against ``V`` BEFORE the truncation
    term, and ``walnuts`` defaults ``V0_chol`` to None. A driver that forgets it
    reports PRIOR complements in mu_pop and omega_pop -- right only where the
    dropped directions move no row, and the truncation term this stage adds is
    the statement that they do.

    Checked on the source because nothing else can check it: the call is one line
    of a 2.7 h fit, the fallback raises nothing, and the numbers it produces are
    the numbers the paper quotes."""
    import ast
    import inspect

    from campaign.stages import fit as fit_stage

    tree = ast.parse(inspect.getsource(fit_stage))
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and getattr(n.func, "id", "") in {"walnuts", "nuts"}]
    assert calls, "stage 9 no longer calls a sampler under a name we recognise"
    for c in calls:
        assert "V0_chol" in {k.arg for k in c.keywords}, (
            "the sampler is called without V0_chol, so a reduced fit reports "
            "prior complements and says nothing about it")


def test_the_truncation_term_is_the_package_path_and_not_this_stage_s_own():
    """Until 2026-08-19 this stage built the width term itself, by augmenting B_u
    with the centring direction. That matrix was right and the package's was not
    -- it was scaling tau_u twice -- which is the whole argument for there being
    one implementation rather than two that agree by inspection."""
    import inspect

    from campaign.stages import fit as fit_stage

    src = inspect.getsource(fit_stage.build)
    assert "truncation_blocks(" in src
    assert "column_stack" not in src, (
        "stage 9 is building its own centring column again; the package prices "
        "both blocks from the Basis objects, which carry the site and the hold")


def test_an_asserted_marginal_reaches_the_fit_spec_as_a_held_coordinate(tmp_path):
    """`Prior.asserted` is the project's claim that it STATES a marginal rather
    than eliciting it. The basis holds those coordinates out of both spans, and
    the spec has to say which of the dropped ones are asserted: a zero row of B
    says only that the fit does not sample the coordinate, and the reporting draw
    hands back everything it is not told to withhold."""
    from types import SimpleNamespace

    from campaign.stages import problem as problem_stage

    cfg = load_config(_write_config(tmp_path))
    rng = np.random.default_rng(3)
    held = (2,)

    def basis(k, centred):
        free = np.ones(P, dtype=bool)
        free[list(held)] = False
        M = rng.normal(size=(P, k + 1))
        M[list(held)] = 0.0
        M[:, 0] = np.where(free, 1.0, 0.0) / np.sqrt(free.sum())
        B = np.linalg.qr(M)[0][:, 1:] if centred else np.linalg.qr(M[:, 1:])[0]
        B[list(held)] = 0.0
        return B

    parts = {"prior": _tiny_prior(),
             "measurement": SimpleNamespace(X_gamma=np.zeros((1, 3))),
             "log_R_0": np.zeros(0), "sigma_R": np.zeros(0)}
    spec = problem_stage.fit_spec(cfg, parts, mu_basis=basis(2, False),
                                  u_basis=basis(2, True), held=held)
    assert spec.mu_held == held and spec.u_held == held
    assert spec.dim_gamma == 3

    # and an unreduced spec asserts nothing, because there is nothing dropped
    plain = problem_stage.fit_spec(cfg, parts, held=held)
    assert plain.mu_held == () and plain.u_held == ()
