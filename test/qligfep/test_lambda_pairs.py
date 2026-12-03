"""The two state weights of every production window must sum to one."""

from types import SimpleNamespace

import pytest

from QligFEP.IO import get_lambdas
from QligFEP.templates.qfep import complementary_lambda, format_energy_files


@pytest.mark.parametrize("sampling", ["sigmoidal", "linear", "exponential", "reverse_exponential"])
@pytest.mark.parametrize("windows", [10, 50])
def test_window_weights_sum_to_one(sampling, windows):
    for first in get_lambdas(windows, sampling):
        second = complementary_lambda(first)
        assert float(first) + float(second) == pytest.approx(1.0, abs=1e-9)
        assert not second.startswith("-")


def test_the_mirrored_window_is_not_the_complement_for_exponential_sampling():
    """Why the second weight cannot be read from the mirrored position of the schedule."""
    lambdas = get_lambdas(10, "exponential")
    mirrored = lambdas[len(lambdas) - 2]
    assert lambdas[1] == "0.990"
    assert mirrored == "0.550"
    assert complementary_lambda(lambdas[1]) == "0.010"


def _production_energy_files(monkeypatch, tmp_path, lambdas, start):
    """Energy files and weights the production md inputs are written with."""
    import QligFEP.qligfep as module

    written = []

    def record(**kwargs):
        written.append((kwargs["energy_file"], kwargs["lambda1"], kwargs["lambda2"]))
        return ""

    monkeypatch.setattr(module, "render_md_input", record)
    run = module.QligFEP.__new__(module.QligFEP)
    run.production = True
    config = SimpleNamespace(params=SimpleNamespace())
    writer = run._write_production_05 if start == "0.5" else run._write_production_1
    writer(lambdas, str(tmp_path), config, "", "", [])
    return written


@pytest.mark.parametrize("sampling", ["sigmoidal", "linear", "exponential", "reverse_exponential"])
@pytest.mark.parametrize("windows", [10, 11, 50])
def test_qfep_reads_the_energy_files_the_md_inputs_write(monkeypatch, tmp_path, sampling, windows):
    """qfep.inp must list exactly the energy files of the production windows."""
    lambdas = get_lambdas(windows, sampling)
    written = _production_energy_files(monkeypatch, tmp_path, lambdas, start="1")
    assert [name for name, _, _ in written] == format_energy_files(lambdas)
    for _, first, second in written:
        assert float(first) + float(second) == pytest.approx(1.0, abs=1e-9)


@pytest.mark.parametrize("sampling", ["sigmoidal", "linear"])
def test_qfep_reads_the_energy_files_of_a_mid_lambda_start(monkeypatch, tmp_path, sampling):
    lambdas = get_lambdas(10, sampling)
    written = _production_energy_files(monkeypatch, tmp_path, lambdas, start="0.5")
    assert sorted(name for name, _, _ in written) == sorted(format_energy_files(lambdas))


def test_mid_lambda_start_needs_a_window_at_one_half(monkeypatch, tmp_path):
    with pytest.raises(ValueError, match="0.500"):
        _production_energy_files(monkeypatch, tmp_path, get_lambdas(10, "exponential"), start="0.5")
