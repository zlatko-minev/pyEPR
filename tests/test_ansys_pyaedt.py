"""
Tests for pyEPR.ansys_pyaedt — the PyAEDT (gRPC) HFSS backend.

The backend talks to HFSS through Ansys's PyAEDT API over gRPC, but its
*physics* (the junction participation formula), its unit parsing, and its
session-targeting logic are pure Python and are tested here without Ansys,
COM, PyAEDT, or Windows.

Only the single ``@pytest.mark.hfss`` test needs a live AEDT session; it is
skipped in CI and is also skipped locally unless the env var
``PYEPR_PYAEDT_TEST_PROJECT`` points at a solved demo ``.aedt`` project.

Designed to run on Linux/macOS/Windows with no optional dependencies.
"""
import os
from types import SimpleNamespace

import numpy as np
import pytest

from pyEPR import DistributedAnalysis, ProjectInfo, config
from pyEPR.ansys_pyaedt import (
    PyaedtDistributedAnalysis,
    compute_p_mj,
    _parse_henries,
    _owning_session_from_lock,
    _require_pyaedt,
)


# ── compute_p_mj — the junction participation formula ───────────────────────

# Golden values from the demo transmon, validated digit-for-digit against the
# COM path (qubit eigenmode 4.815509 GHz, Lj 12.9201 nH).
GOLDEN_V = -2.200983e-05
GOLDEN_FREQ_HZ = 4.815509e9
GOLDEN_LJ_H = 12.9201e-9
GOLDEN_UE_RAW = 4.198685e-23


def test_compute_p_mj_matches_golden_transmon():
    p, sign = compute_p_mj(
        V_peak=GOLDEN_V,
        freq_hz=GOLDEN_FREQ_HZ,
        Lj_henries=GOLDEN_LJ_H,
        U_E_raw=GOLDEN_UE_RAW,
    )
    assert p == pytest.approx(0.9755, abs=2e-3)
    assert sign == -1


def test_compute_p_mj_sign_follows_voltage():
    common = dict(freq_hz=GOLDEN_FREQ_HZ, Lj_henries=GOLDEN_LJ_H, U_E_raw=GOLDEN_UE_RAW)
    p_pos, s_pos = compute_p_mj(V_peak=abs(GOLDEN_V), **common)
    p_neg, s_neg = compute_p_mj(V_peak=-abs(GOLDEN_V), **common)
    assert s_pos == +1 and s_neg == -1
    # participation is sign-independent (V enters squared)
    assert p_pos == pytest.approx(p_neg)


def test_compute_p_mj_capacitance_lowers_participation():
    base, _ = compute_p_mj(
        V_peak=GOLDEN_V, freq_hz=GOLDEN_FREQ_HZ,
        Lj_henries=GOLDEN_LJ_H, U_E_raw=GOLDEN_UE_RAW,
    )
    with_cj, _ = compute_p_mj(
        V_peak=GOLDEN_V, freq_hz=GOLDEN_FREQ_HZ,
        Lj_henries=GOLDEN_LJ_H, U_E_raw=GOLDEN_UE_RAW,
        Cj_farads=1e-15,
    )
    # adding junction capacitance grows the normalization → smaller p_mj
    assert with_cj < base


def test_compute_p_mj_rejects_bad_inputs():
    with pytest.raises(ValueError):
        compute_p_mj(V_peak=1.0, freq_hz=0.0, Lj_henries=GOLDEN_LJ_H, U_E_raw=1e-23)
    with pytest.raises(ValueError):
        compute_p_mj(V_peak=1.0, freq_hz=GOLDEN_FREQ_HZ, Lj_henries=0.0, U_E_raw=1e-23)
    with pytest.raises(ValueError):
        # non-positive electric energy → undefined normalization
        compute_p_mj(V_peak=1.0, freq_hz=GOLDEN_FREQ_HZ, Lj_henries=GOLDEN_LJ_H, U_E_raw=0.0)


# ── _parse_henries — inductance string → SI Henries ─────────────────────────

@pytest.mark.parametrize("expr,expected", [
    ("12.9201nH", 12.9201e-9),
    ("5uH", 5e-6),
    ("2mH", 2e-3),
    ("1.5H", 1.5),
    ("12.9201NH", 12.9201e-9),   # case-insensitive
    ("  3nH ", 3e-9),            # surrounding whitespace
    ("800pH", 800e-12),
    ("4e-9", 4e-9),             # unit-less / already SI
    ("4.2", 4.2),
])
def test_parse_henries(expr, expected):
    assert _parse_henries(expr) == pytest.approx(expected)


# ── _owning_session_from_lock — .aedt.lock targeting ────────────────────────

def test_owning_session_reads_pid_from_lock(tmp_path):
    project = tmp_path / "Demo.aedt"
    lock = tmp_path / "Demo.aedt.lock"
    lock.write_text("SomeHeader=1\nDesktopProcessID=4242\nOther=x\n")
    grpc = {4242: 50051, 9999: 50060}
    assert _owning_session_from_lock(str(project), grpc) == (4242, 50051)


def test_owning_session_none_when_pid_not_running(tmp_path):
    project = tmp_path / "Demo.aedt"
    (tmp_path / "Demo.aedt.lock").write_text("DesktopProcessID=4242\n")
    assert _owning_session_from_lock(str(project), {9999: 50051}) is None


def test_owning_session_none_when_no_lock(tmp_path):
    project = tmp_path / "Demo.aedt"
    assert _owning_session_from_lock(str(project), {4242: 50051}) is None


# ── lazy PyAEDT import — backend must import without pyaedt ──────────────────

def test_backend_imports_and_constructs_without_pyaedt():
    """Importing the backend and constructing the object must not need PyAEDT."""
    pinfo = SimpleNamespace(
        junctions={}, project_path=None, project_name=None,
        design_name=None, setup_name=None,
    )
    obj = PyaedtDistributedAnalysis(pinfo, aedt_version="2026.1")
    assert obj.junction_names == []
    assert obj.PJ is None  # not analyzed yet


def test_require_pyaedt_raises_clear_error_when_missing(monkeypatch):
    """When pyaedt is absent, the error must name PyAEDT and how to fix it."""
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name.startswith("ansys.aedt"):
            raise ImportError("simulated missing PyAEDT")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(ImportError, match="PyAEDT is required"):
        _require_pyaedt()


# ── connect() forwards student_version to PyAEDT ─────────────────────────────

def _fake_pyaedt(monkeypatch, sessions):
    """Patch ``_require_pyaedt`` with fakes that record the kwargs they get."""
    import pyEPR.ansys_pyaedt as mod

    calls = {}

    def fake_active_sessions(**kwargs):
        calls["active_sessions"] = kwargs
        return sessions

    def fake_hfss(**kwargs):
        calls["Hfss"] = kwargs
        return SimpleNamespace()

    monkeypatch.setattr(mod, "_require_pyaedt", lambda: (fake_hfss, fake_active_sessions))
    monkeypatch.setattr(mod, "_owning_session_from_lock", lambda path, grpc: None)
    return calls


def _pinfo():
    return SimpleNamespace(
        junctions={}, project_path="C:/proj", project_name="demo",
        design_name="d", setup_name="s",
    )


@pytest.mark.parametrize("student", [False, True])
@pytest.mark.parametrize("sessions", [{}, {1234: 50051}], ids=["launch", "attach"])
def test_connect_forwards_student_version(monkeypatch, student, sessions):
    """student_version must reach both the session search and the Hfss() call,
    whether connect() attaches to a running session or launches a new one."""
    calls = _fake_pyaedt(monkeypatch, sessions)
    PyaedtDistributedAnalysis(_pinfo(), student_version=student).connect()
    assert calls["active_sessions"]["student_version"] is student
    assert calls["Hfss"]["student_version"] is student


def test_student_version_defaults_to_false():
    """Default stays False so existing callers keep the full-product behaviour."""
    assert PyaedtDistributedAnalysis(_pinfo()).student_version is False


# ── live extraction (needs AEDT + the solved demo project) ──────────────────

@pytest.mark.hfss
def test_live_pmj_matches_golden():
    """End-to-end p_mj from a live AEDT session equals the golden 0.9755.

    Skipped unless ``PYEPR_PYAEDT_TEST_PROJECT`` points at the solved demo
    ``.aedt``; requires AEDT open with that project. Mirrors the demo notebook.
    """
    project = os.environ.get("PYEPR_PYAEDT_TEST_PROJECT")
    if not project:
        pytest.skip("set PYEPR_PYAEDT_TEST_PROJECT to the solved demo .aedt to run")

    import pyEPR as epr

    pinfo = epr.ProjectInfo(
        project_path=os.path.dirname(project),
        project_name=os.path.splitext(os.path.basename(project))[0],
        design_name="EPR_Sample_Demo",
        setup_name="EPR_Scan",
        do_connect=False,
    )
    pinfo.junctions["j1"] = {"Lj_variable": "Lj_Transmon", "line": "Junction_line"}

    eprd = PyaedtDistributedAnalysis(pinfo, aedt_version="2026.1")
    try:
        eprd.do_EPR_analysis()
    finally:
        eprd.disconnect()

    # qubit mode is the one with participation near unity
    assert eprd.PJ.max() == pytest.approx(0.9755, abs=2e-3)


# ── gRPC results equal the COM path's, for the same fields ──────────────────

class _FakeAedt:
    """An HFSS app with two solved modes, driven only through the calls that
    PyaedtDistributedAnalysis makes."""

    def __init__(self, tmp_path, with_q=True):
        self.working_directory = str(tmp_path)
        self.with_q = with_q
        self.mode = None
        self.stack = []
        self.ofieldsreporter = self.solutions = self.odesign = self

    # values per mode: raw ∫E·ε·E*, raw ∫H·μ·H*, complex line voltage per junction
    FREQS = (4.8, 7.1)
    KAPPA = (4.8e-3, 7.1e-4)
    E_RAW = (4.2e-23, 3.9e-23)
    H_RAW = (0.6e-23, 3.7e-23)
    S_RAW = (2.0e-9, 3.0e-9)   # ∫E·E* over a surface
    V = ({"l1": -1.9e-5 + 1e-7j, "l2": 5e-6 + 0j}, {"l1": 2e-6 + 0j, "l2": 4e-6 + 0j})

    def GetModule(self, name):
        assert name == "Solutions"
        return self

    def EditSources(self, args):
        assert len(args[1][3]) == len(args[1][5]) == len(self.FREQS)
        self.mode = args[1][3].index("1")

    def GetNominalVariation(self):
        return "Lj='12nH' gap='20um'"

    def GetVariableValue(self, name):
        return {"Cj": "3fF"}[name]

    def ExportEigenmodes(self, setup, variation, path):
        with open(path, "w") as fh:
            for i, (f, k) in enumerate(zip(self.FREQS, self.KAPPA), 1):
                fh.write(f"{i} {f} +j {k / 2} GHz {f / k}\n" if self.with_q else f"{i} {f} GHz\n")

    def CalcStack(self, op):
        self.stack = []

    def __getattr__(self, name):
        if name not in ("EnterQty", "ClcMaterial", "CalcOp", "EnterVol", "EnterLine", "EnterSurf"):
            raise AttributeError(name)
        return lambda *args: self.stack.append((name, *args))

    def CalculatorWrite(self, path, solution, variation):
        self.variation = variation
        s = self.stack
        energy = lambda field, material: [  # noqa: E731
            ("EnterQty", field), ("ClcMaterial", material, "mult"), ("EnterQty", field),
            ("CalcOp", "Conj"), ("CalcOp", "Dot"), ("CalcOp", "Real"),
            ("EnterVol", "AllObjects"), ("CalcOp", "Integrate"),
        ]
        if s == energy("E", "Permittivity (epsi)"):
            value = self.E_RAW[self.mode]
        elif s == energy("H", "Permeability (mu)"):
            value = self.H_RAW[self.mode]
        elif s[-2][0] == "EnterSurf":
            value = self.S_RAW[self.mode]
        else:
            volts = self.V[self.mode][s[2][1]]
            value = volts.real if s[1] == ("CalcOp", "Real") else volts.imag
        with open(path, "w") as fh:
            fh.write(f"header\n{value!r}\n")


JUNCTIONS = {
    "j1": {"line": "l1", "Lj_henries": 12.9e-9, "Cj_farads": 2e-15},
    "j2": {"line": "l2", "Lj_henries": 9.1e-9, "Cj_farads": 0.0},
}


def _grpc(tmp_path, junctions=JUNCTIONS, surfaces=None, variation="", **kwargs):
    pinfo = ProjectInfo(do_connect=False, setup_name="Setup", junctions=junctions,
                        dielectric_surfaces=surfaces)
    eprd = PyaedtDistributedAnalysis(pinfo)
    eprd._hfss = _FakeAedt(tmp_path, **kwargs)
    return eprd.do_EPR_analysis(variation)


def _com_mode(mode):
    """What DistributedAnalysis computes from the same energies and voltages."""
    omega = 2 * np.pi * _FakeAedt.FREQS[mode] * 1e9

    def current(variation, line, Lj, Cj):
        v = _FakeAedt.V[mode][line]
        volts = np.sign(v.real) * abs(v)
        return volts / (omega * Lj), volts, None

    stub = SimpleNamespace(
        pinfo=SimpleNamespace(
            junctions=JUNCTIONS, options=SimpleNamespace(method_calc_P_mj="line_voltage")
        ),
        calc_current_using_line_voltage=current,
    )
    Ljs = {k: j["Lj_henries"] for k, j in JUNCTIONS.items()}
    Cjs = {k: j["Cj_farads"] for k, j in JUNCTIONS.items()}
    return DistributedAnalysis.calc_p_junction(
        stub, "0", _FakeAedt.H_RAW[mode] / 2, _FakeAedt.E_RAW[mode] / 2, Ljs, Cjs
    )


def test_grpc_participations_and_energies_match_com(tmp_path):
    eprd = _grpc(tmp_path)
    for mode in range(2):
        Pj, Sj, PCj, _, _, energies = _com_mode(mode)
        np.testing.assert_allclose(eprd.PJ[mode], Pj, rtol=1e-12)
        np.testing.assert_allclose(eprd.PJ_cap[mode], PCj, rtol=1e-12)
        np.testing.assert_array_equal(eprd.SJ[mode], Sj)
        for key, value in eprd.energies[mode].items():
            assert value == pytest.approx(energies[key], rel=1e-12), key


def test_grpc_rescales_participations_as_com_does(tmp_path):
    eprd = _grpc(tmp_path)
    qa = eprd.to_quantum_analysis()
    PJ = qa.get_epr_base_matrices("0")[0]
    # Default renorm_pj=2: a participation above 0.15 is scaled so that the mode's
    # total agrees with the magnetic field energy; smaller ones stay as they are.
    for mode in range(2):
        e = _com_mode(mode)[5]
        mean = (e["U_tot_cap"] + e["U_tot_ind"]) / 2
        scale = (mean - e["U_H"]) / mean / eprd.PJ[mode].sum()
        expected = np.where(eprd.PJ[mode] > 0.15, eprd.PJ[mode] * scale, eprd.PJ[mode])
        np.testing.assert_allclose(PJ[mode], expected, rtol=1e-12)
    assert abs(PJ[0, 0] / eprd.PJ[0, 0] - 1) > 1e-3  # the case does rescale


def test_analyze_agrees_with_quantum_analysis(tmp_path):
    eprd = _grpc(tmp_path)
    f_nd, chi = eprd.analyze(cos_trunc=6, fock_trunc=6)
    qa = eprd.to_quantum_analysis()
    qa.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(chi, qa.results["0"]["chi_ND"], rtol=1e-9)
    np.testing.assert_allclose(np.array(f_nd) * 1e-6, qa.results["0"]["f_ND"], rtol=1e-12)


@pytest.mark.parametrize("modes, numbers", [([1], [1]), ([1, 0], [1, 0]), ([1, 1], [1])])
def test_selected_modes_keep_their_hfss_numbers(tmp_path, modes, numbers):
    """As on the COM path, the results are labeled with the HFSS mode numbers."""
    trunc = dict(cos_trunc=6, fock_trunc=6, print_result=False)
    expected = _grpc(tmp_path).to_quantum_analysis().analyze_variation("0", modes=[1], **trunc)

    eprd = _grpc(tmp_path).do_EPR_analysis(modes=modes)
    qa = eprd.to_quantum_analysis()
    for table in (qa.PM, qa.PM_cap, qa.SM, qa.sols, qa.Qm_coupling, qa.freqs_hfss, qa.Qs,
                  qa.I_peak, qa.V_peak):
        assert list(table["0"].index) == numbers
    assert list(qa.OM["0"].columns) == list(qa.ansys_energies["0"]) == qa.modes["0"] == numbers

    res = qa.analyze_variation("0", modes=[1], **trunc)
    for key in ("f_0", "f_1", "f_ND", "chi_O1", "chi_ND", "Pm_normed", "ZPF"):
        np.testing.assert_allclose(res[key], expected[key], err_msg=key)
    assert list(res["f_0"].index) == [1]

    # The arrays of the class itself have one row per analyzed mode, in the order given.
    np.testing.assert_allclose(eprd.epr_zpf()[numbers.index(1)], res["ZPF"][0])
    chi = eprd.analyze(cos_trunc=6, fock_trunc=6)[1]
    np.testing.assert_allclose(chi, qa.analyze_variation("0", **trunc)["chi_ND"], rtol=1e-9)


@pytest.mark.parametrize("with_q", [True, False])
def test_grpc_quality_factors(tmp_path, with_q):
    expected = [1e3, 1e4] if with_q else [np.inf, np.inf]
    np.testing.assert_allclose(_grpc(tmp_path, with_q=with_q).Qs, expected)


@pytest.mark.parametrize("variation, Lj", [("", 12e-9), ("Lj='14nH' gap='20um'", 14e-9)])
def test_grpc_fields_and_lj_are_of_the_requested_variation(tmp_path, variation, Lj):
    eprd = _grpc(tmp_path, junctions={"j1": {"line": "l1", "Lj_variable": "Lj"}},
                 variation=variation)
    assert eprd.Ljs == pytest.approx([Lj])
    assert eprd._hfss.variation == ["Lj:=", f"{Lj * 1e9:.0f}nH", "gap:=", "20um", "Phase:=", "0deg"]
    assert eprd.to_quantum_analysis().get_frequencies(swp_variable="Lj") is not None


@pytest.mark.parametrize("variation", ["Lj=14nH", "Lj='14nH',gap='20um'"])
def test_unreadable_variation_raises(tmp_path, variation):
    with pytest.raises(ValueError, match="cannot read"):
        _grpc(tmp_path, variation=variation)


def test_junction_capacitance_is_the_same_as_com(tmp_path):
    junction = {"line": "l1", "Lj_variable": "Lj"}
    junctions = {"j1": junction,
                 "j2": {**junction, "Cj_farads": 2e-15},
                 "j3": {**junction, "Cj_variable": "Cj"},
                 "j4": {**junction, "Cj_variable": "Cj", "Cj_farads": 0}}
    com = SimpleNamespace(pinfo=SimpleNamespace(junctions=junctions),
                          _hfss_variables={"0": {"_Lj": "12nH", "_Cj": "3fF"}})
    Ljs, Cjs = DistributedAnalysis.get_junctions_L_and_C(com, "0")
    eprd = _grpc(tmp_path, junctions=junctions)
    np.testing.assert_allclose(eprd.Ljs, Ljs)
    np.testing.assert_allclose(eprd.Cjs, Cjs)
    np.testing.assert_allclose(Cjs, [0, 2e-15, 3e-15, 0])

    # COM ignored Cj_variable before, so scripts may name a variable that HFSS lacks.
    junction["Cj_variable"] = "Cj_alice"
    with pytest.raises(KeyError, match="Cj_variable 'Cj_alice' is not a variable"):
        DistributedAnalysis.get_junctions_L_and_C(com, "0")


@pytest.mark.parametrize("surfaces, name, th", [
    (["top"], "top", None),
    ({"top": {"th": 5e-9}}, "top", 5e-9),
    (["AllObjects"], "AllObjects", None),
])
def test_grpc_surface_q(tmp_path, surfaces, name, th):
    from pyEPR.calcs.constants import epsilon_0

    sols = _grpc(tmp_path, surfaces=surfaces).to_quantum_analysis().sols["0"]
    d = config.dissipation
    p_surf = (np.array(_FakeAedt.S_RAW) * (th or d.th) * epsilon_0 * d.eps_r
              / np.array(_FakeAedt.E_RAW))
    np.testing.assert_allclose(sols[f"Qsurf_{name}"], 1 / (p_surf * d.tan_delta_surf))


def test_q_coupling_is_empty_without_ports(tmp_path):
    assert _grpc(tmp_path).to_quantum_analysis().Qm_coupling["0"].shape == (2, 0)


def test_design_without_junctions(tmp_path):
    eprd = _grpc(tmp_path, junctions={})
    f_nd, chi = eprd.analyze(cos_trunc=6, fock_trunc=6)
    np.testing.assert_allclose(np.array(f_nd) * 1e-9, _FakeAedt.FREQS)
    np.testing.assert_allclose(chi, 0, atol=1e-6)
    qa = eprd.to_quantum_analysis()
    qa.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(qa.results["0"]["f_0"], np.array(_FakeAedt.FREQS) * 1e3)


def test_junctions_are_read_when_analyzing(tmp_path):
    """As in DistributedAnalysis, a junction added after construction is analyzed."""
    pinfo = ProjectInfo(do_connect=False, setup_name="Setup")
    eprd = PyaedtDistributedAnalysis(pinfo)
    eprd._hfss = _FakeAedt(tmp_path)
    pinfo.junctions.update(JUNCTIONS)
    assert eprd.do_EPR_analysis().PJ.shape == (2, 2)
    assert eprd.to_quantum_analysis().PM["0"].shape == (2, 2)


def test_failed_analysis_keeps_the_previous_results(tmp_path):
    eprd = _grpc(tmp_path)
    with pytest.raises(IndexError):
        eprd.do_EPR_analysis("Lj='14nH' gap='20um'", modes=[2])
    assert eprd.to_quantum_analysis()._hfss_variables["0"]["_Lj"] == "12nH"
