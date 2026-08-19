"""Layered population-spread (omega) prior source."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest
import yaml

from elicitation.omega import build_omega_center as _build_omega_center
from elicitation.omega import load_omega_overrides
from elicitation.roles import (CLASS_PRIOR_TAU, DEFAULT_OMEGA_CSV,
                               OMEGA_GLOBAL_DEFAULT, ROLE_OMEGA)


def build_omega_center(param_names, *, overrides_path=DEFAULT_OMEGA_CSV, **kw):
    """The project binding, which ``elicitation.omega`` deliberately does not make.

    That module is generic over the role map, the global default and the tau,
    so every caller injects this project's three -- the campaign does it in
    ``campaign/stages/prior.py``. Repeated here rather than imported because
    there is no shared binding to import, and stating it once at the top beats
    threading three kwargs through nineteen call sites.

    Before the 2026-08-19 split this file imported ``workflows.omega_prior``,
    which was that binding and stayed with the model. Level 4's reader,
    ``load_population_n``, is not carried at all: no pdac parameter resolves at
    that level today, so the two tests that passed it were asserting a layer
    the live path can no longer reach.
    """
    return _build_omega_center(
        param_names, role_omega=ROLE_OMEGA, global_default=OMEGA_GLOBAL_DEFAULT,
        overrides_path=overrides_path, tau=CLASS_PRIOR_TAU, **kw)

# The shrinkage math itself (shrink_toward_prior monotonicity / uninformative-n)
# is tested in qsp-inference (tests/unit/test_targets_omega.py); here we test the
# pdac binding: the ROLE_OMEGA map, the real priors/targets, and provenance.


@pytest.fixture
def overrides_csv(tmp_path):
    p = tmp_path / "omega_priors.csv"
    p.write_text(
        "# a comment line, skipped\n"
        "name,role,omega,rationale\n"
        "rho_CD8_max,packing_limit,,packing geometry\n"
        "rho_collagen,material_constant,,fibril density\n"
        "k_special,default,0.9,authored belief\n"
    )
    return p


def test_unlisted_param_gets_global_default(overrides_csv):
    omega, prov = build_omega_center(["k_whatever"], overrides_path=overrides_csv)
    assert omega[0] == pytest.approx(OMEGA_GLOBAL_DEFAULT)
    assert prov[0].level == "global_default"


def test_role_and_explicit_layers(overrides_csv):
    names = ["rho_CD8_max", "rho_collagen", "k_special"]
    omega, prov = build_omega_center(names, overrides_path=overrides_csv)
    assert omega[0] == pytest.approx(ROLE_OMEGA["packing_limit"])
    assert omega[1] == pytest.approx(ROLE_OMEGA["material_constant"])
    assert omega[2] == pytest.approx(0.9)  # explicit beats role
    assert [e.level for e in prov] == ["role", "role", "explicit"]


def test_packing_limits_are_tighter_than_default(overrides_csv):
    """The whole point: rho_CD8_max's flat-SBI sigma=1.5 must not become a 180% CV."""
    omega, _ = build_omega_center(["rho_CD8_max", "k_whatever"], overrides_path=overrides_csv)
    assert omega[0] < omega[1] < 1.5


def test_missing_overrides_file_is_not_an_error(tmp_path):
    omega, prov = build_omega_center(["k_a"], overrides_path=tmp_path / "nope.csv")
    assert omega[0] == pytest.approx(OMEGA_GLOBAL_DEFAULT)
    assert prov[0].level == "global_default"


def test_unknown_role_rejected(tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("name,role,omega,rationale\nk_a,not_a_role,,x\n")
    with pytest.raises(ValueError, match="unknown role"):
        load_omega_overrides(p, role_omega=ROLE_OMEGA)


def test_implausible_explicit_omega_rejected(tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("name,role,omega,rationale\nk_a,default,50,x\n")
    with pytest.raises(ValueError, match="implausible omega"):
        load_omega_overrides(p, role_omega=ROLE_OMEGA)


# --- level 4: data shrinkage (MBMA), not substitution -----------------------


def test_data_pulls_omega_but_small_n_does_not_pin_it(overrides_csv):
    """A 6-donor SD is ~30% uncertain — it must PULL omega, not replace it."""
    omega, prov = build_omega_center(
        ["k_whatever"],
        overrides_path=overrides_csv,
        population_sigma={"k_whatever": 1.0},
        population_n={"k_whatever": 6},
    )
    assert prov[0].level == "data_shrunk"
    # strictly between the prior (0.35) and the raw data (1.0)
    assert OMEGA_GLOBAL_DEFAULT < omega[0] < 1.0


def test_large_n_lets_data_dominate(overrides_csv):
    omega, _ = build_omega_center(
        ["k_whatever"],
        overrides_path=overrides_csv,
        population_sigma={"k_whatever": 1.0},
        population_n={"k_whatever": 500},
    )
    assert omega[0] == pytest.approx(1.0, rel=0.05)


def test_data_cannot_smuggle_past_a_tight_role(overrides_csv):
    """A tight role still shrinks a wide sample SD — the class prior has teeth."""
    omega, _ = build_omega_center(
        ["rho_CD8_max"],
        overrides_path=overrides_csv,
        population_sigma={"rho_CD8_max": 1.5},
        population_n={"rho_CD8_max": 4},
    )
    assert omega[0] < 1.0


# --- integration with the real repo files -----------------------------------


def test_real_priors_are_no_longer_over_dispersed():
    """Every real parameter must come out with a defensible omega, not a flat-SBI width."""
    names = [r["name"] for r in csv.DictReader(open("parameters/pdac_priors.csv"))]
    omega, prov = build_omega_center(names)
    assert len(omega) == len(names)
    # Nothing rides a 150%+ CV any more. The bound is the widest declared role
    # rather than a fixed number: a wide omega is fine when a role asserted it and
    # never when it leaked in from a flat-SBI marginal, and that is the difference
    # the test is for.
    assert omega.max() <= max(ROLE_OMEGA.values()), f"omega too wide: {omega.max()}"
    assert omega.min() >= min(ROLE_OMEGA.values())
    assert {e.level for e in prov} <= {"global_default", "role", "explicit", "data_shrunk"}


def test_real_packing_limits_are_tight():
    names = ["rho_CD8_max", "rho_Mac_max", "rho_collagen", "phi_col_max"]
    omega, _ = build_omega_center(names)
    assert np.all(omega < OMEGA_GLOBAL_DEFAULT)


def test_genuine_drivers_are_wide():
    """Guards the curation call: these LOOK like constants but are real patient axes.

    They sat at the global default while the file's own prose called them the
    largest sources of patient variation, because no role went wider than default.
    Landing on ``patient_trait`` by role, not by fallback, is what the test holds --
    and on that role rather than ``lumped``, since the warrant here is that a
    clinician observes the variation, not that the model is coarse.
    """
    names = ["f_stroma_max", "E_ref", "K_stiff_niche"]
    omega, prov = build_omega_center(names)
    assert np.all(omega == pytest.approx(ROLE_OMEGA["patient_trait"]))
    assert all(e.level == "role" and e.role == "patient_trait" for e in prov)


def test_the_gate_width_is_the_derived_one_and_not_its_role():
    """``initial_tumour_diameter`` left the list above when it stopped being inferred.

    It is the diameter ``evolve_to_diagnosis`` integrates to, so it says when a
    patient was observed rather than how they behave, and the fit holds both its
    centre and its width. That makes it the one width here that is measured
    rather than assigned, and it now ships at the measurement: 0.40 from the
    presentation-size literature, against a ``patient_trait`` role value of 0.70
    that asserted a 95% range of 0.8-12.6 cm.

    The column stood empty while ``omega_0`` was hashed into pool_meta.json and
    the pool guard refused a moved hash in EITHER direction, which stranded a
    tightening as surely as a widening. That guard reads direction now, so this
    asserts the value rather than the reason it could not be written.

    It left ``omega_priors.csv`` on 2026-08-18 for ``campaign.yaml``'s
    ``asserted`` block, which is why the role table no longer answers for it and
    this reads the campaign instead. The point of the test is unchanged: the
    width in force is the measured 0.40 and not a role's 0.70.
    """
    _, prov = build_omega_center(["initial_tumour_diameter"])
    # Not in the elicitation any more -- a number nobody elicited must not read
    # from a role table as though somebody had.
    assert prov[0].level == "global_default"

    cfg = yaml.safe_load(Path("campaign/campaign.yaml").read_text())
    held = cfg["asserted"]["initial_tumour_diameter"]
    assert held["omega"] == pytest.approx(0.40)
    assert held["omega"] < ROLE_OMEGA["patient_trait"]


def test_the_role_table_spans_both_directions():
    """A table that can only tighten under-disperses the axes that separate patients."""
    assert max(ROLE_OMEGA.values()) > OMEGA_GLOBAL_DEFAULT
    assert min(ROLE_OMEGA.values()) < OMEGA_GLOBAL_DEFAULT


def test_every_role_states_a_warrant_not_a_width():
    """``high`` named the width and so collected two incompatible arguments."""
    assert "high" not in ROLE_OMEGA
    assert {"patient_trait", "lumped", "structural"} <= set(ROLE_OMEGA)


def test_lumped_sits_at_the_log_midpoint_of_its_neighbours():
    """0.50 is derived, not picked, so neither neighbour is privileged."""
    mid = np.sqrt(ROLE_OMEGA["default"] * ROLE_OMEGA["patient_trait"])
    assert ROLE_OMEGA["lumped"] == pytest.approx(mid, abs=0.01)


def test_structural_is_tighter_than_a_material_constant():
    """A numerical gate is not a physical quantity, so it does not even get one's spread."""
    assert ROLE_OMEGA["structural"] < ROLE_OMEGA["material_constant"]
