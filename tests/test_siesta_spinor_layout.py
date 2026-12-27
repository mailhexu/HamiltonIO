"""Ordinary SIESTA parsing must preserve sisl's spinor operator layout."""

import numpy as np
import pytest

sisl = pytest.importorskip("sisl")


@pytest.mark.parametrize("spin", ["non-collinear", "spin-orbit"])
def test_ordinary_spinor_parser_matches_native_operators(tmp_path, spin):
    from HamiltonIO.siesta import SislParser

    geometry = sisl.Geometry(
        [[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]],
        atoms=sisl.Atom("H", orbitals=[sisl.AtomicOrbital("1s")]),
        lattice=sisl.Lattice(np.eye(3) * 5),
    )
    ham = sisl.Hamiltonian(geometry, spin=spin, orthogonal=False)
    if spin == "non-collinear":
        ham[0, 0] = [0.2, 0.6, 0.17, 0.11, 1.0]
        ham[1, 1] = [-0.3, 0.9, -0.08, 0.19, 1.1]
        ham[0, 1] = ham[1, 0] = [0.05, -0.02, 0.04, 0.12, 0.03]
    else:
        ham[0, 0] = [0.2, 0.6, 0.17, 0.11, 0, 0, 0.17, -0.11, 1.0]
        ham[1, 1] = [-0.3, 0.9, -0.08, 0.19, 0, 0, -0.08, -0.19, 1.1]
        ham[0, 1] = [0.05, -0.02, 0.04, 0.12, 0.09, -0.05, 0.07, -0.03, 0.03]
        ham[1, 0] = [0.05, -0.02, 0.07, 0.03, -0.09, 0.05, 0.04, -0.12, 0.03]
    ham.write(tmp_path / "toy.nc")
    fdf = tmp_path / "toy.fdf"
    fdf.write_text(
        "SystemLabel toy\nLatticeConstant 1 Ang\n"
        "%block LatticeVectors\n5 0 0\n0 5 0\n0 0 5\n%endblock LatticeVectors\n"
        "NumberOfAtoms 2\nNumberOfSpecies 1\n"
        "%block ChemicalSpeciesLabel\n1 1 H\n%endblock ChemicalSpeciesLabel\n"
        "AtomicCoordinatesFormat Ang\n%block AtomicCoordinatesAndAtomicSpecies\n"
        "0 0 0 1\n1.2 0 0 1\n%endblock AtomicCoordinatesAndAtomicSpecies\n"
    )
    model = SislParser(str(fdf)).get_model()
    for k in [[0, 0, 0], [0.17, -0.2, 0.31]]:
        h_actual, s_actual = model.gen_ham(k)
        np.testing.assert_allclose(
            h_actual, ham.Hk(k=k, gauge="R", format="array"), atol=1e-12
        )
        np.testing.assert_allclose(
            s_actual, ham.Sk(k=k, gauge="R", format="array"), atol=1e-12
        )
