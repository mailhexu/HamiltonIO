"""Public complete-spectrum SIESTA import contract; no H/S runtime inputs."""

import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

sisl = pytest.importorskip("sisl")


@pytest.fixture
def fixture_root():
    configured = os.environ.get("TB2J_WFSX_FIXTURES")
    if not configured:
        pytest.skip("Set TB2J_WFSX_FIXTURES to the pinned TB2J fixture directory")
    return Path(configured)


def metadata_for(case: Path):
    fixture = json.loads((case / "fixture.json").read_text())
    structure, electrons, spin = (
        fixture["structure"],
        fixture["electrons"],
        fixture["spin"],
    )
    return {
        "schema_version": 1,
        "cell_angstrom": structure["cell_angstrom"],
        "positions_angstrom": structure["positions_angstrom"],
        "atom_symbols": structure["atom_symbols"],
        "orbital_names_by_atom": structure["wfsx_basis_orbitals_by_atom"],
        "nspin": spin["nspin"],
        "spinor_layout": "interleaved" if spin["nspin"] in (4, 8) else None,
        "gauge": "orbital",
        "eigenvalue_reference": "absolute-eV",
        "fermi_energy_ev": electrons["fermi_energy_ev"],
        "fermi_source": electrons["fermi_energy_source"],
        "electron_count": electrons["total_electrons"],
        "electron_source": electrons["total_electrons_source"],
        "occupation_convention": electrons["occupation_convention"],
        "electronic_temperature_k": electrons["electronic_temperature_k"],
        "source_provenance": fixture["producer_run_id"],
        "weight_semantics": fixture["kpoints"]["weight_semantics"],
        "scalar_symmetry": spin["scalar_symmetry"] or {},
    }, fixture


@pytest.mark.parametrize(
    "fixture",
    [
        "scalar_nspin1",
        "collinear_nspin2_full",
        "collinear_nspin2_reduced",
        "noncollinear_nspin4_full",
    ],
)
def test_complete_stream_matches_native_operators_without_hs_inputs(
    fixture_root, tmp_path, monkeypatch, fixture
):
    sisl = pytest.importorskip("sisl")
    import scipy.linalg

    from HamiltonIO.siesta.sisl_wrapper import SislParser
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    case = fixture_root / fixture
    metadata, original = metadata_for(case)
    ham = sisl.get_sile(str(case / original["files"]["hsx"])).read_hamiltonian()
    source = tmp_path / "states.WFSX"
    shutil.copyfile(case / original["files"]["wfsx"], source)
    assert list(tmp_path.iterdir()) == [source]
    get_sile = sisl.get_sile

    def forbid_diagonalization(*args, **kwargs):
        pytest.fail("import attempted electronic diagonalization or ordinary parsing")

    def wfsx_only(path, *args, **kwargs):
        assert Path(path).resolve() == source
        return get_sile(path, *args, **kwargs)

    monkeypatch.setattr(sisl, "get_sile", wfsx_only)
    monkeypatch.setattr(SislParser, "__init__", forbid_diagonalization)
    for module in (np.linalg, scipy.linalg):
        for name in ("eig", "eigh", "eigvals", "eigvalsh"):
            monkeypatch.setattr(module, name, forbid_diagonalization)
    count = 0
    with SiestaWFSXParser(source, metadata).open() as stream:
        assert stream.metadata.nspin == metadata["nspin"]
        for block in stream.iter_eigenstates():
            k = block.kpoint.copy()  # sisl's Cython oracle requires a writable buffer.
            kwargs = {"spin": block.spin} if metadata["nspin"] == 2 else {}
            h = ham.Hk(k=k, gauge="R", format="array", **kwargs)
            overlap = ham.Sk(k=k, gauge="R", format="array")
            c, energies = block.coefficients, block.eigenvalues
            assert c.dtype == np.complex128
            assert block.coefficient_dtype == "complex64"
            assert block.energy_dtype == "float64"
            np.testing.assert_array_equal(block.state_ids, np.arange(len(energies)))
            np.testing.assert_allclose(
                h @ c, (overlap @ c) * energies, atol=2e-5, rtol=1e-5
            )
            np.testing.assert_allclose(
                c.conj().T @ overlap @ c, np.eye(len(energies)), atol=2e-5, rtol=1e-5
            )
            dual = np.linalg.solve(c, np.eye(len(energies))).conj().T
            np.testing.assert_allclose(
                dual @ dual.conj().T, overlap, atol=2e-5, rtol=1e-5
            )
            np.testing.assert_allclose(
                (dual * energies) @ dual.conj().T, h, atol=2e-5, rtol=1e-5
            )
            group = original["states"]["groups"][count]
            assert block.original_index == group["group_index"]
            np.testing.assert_array_equal(block.original_state_ids, group["state_ids"])
            count += 1
    assert count == len(original["states"]["groups"])


def _copy_fixture_wfsx(fixture_root: Path, tmp_path: Path, fixture_name: str):
    case = fixture_root / fixture_name
    metadata, manifest = metadata_for(case)
    source = tmp_path / f"{fixture_name}.WFSX"
    shutil.copyfile(case / manifest["files"]["wfsx"], source)
    return source, metadata, manifest


@pytest.mark.parametrize(
    "field",
    [
        "schema_version",
        "cell_angstrom",
        "positions_angstrom",
        "atom_symbols",
        "orbital_names_by_atom",
        "nspin",
        "gauge",
        "eigenvalue_reference",
        "fermi_energy_ev",
        "fermi_source",
        "electron_count",
        "electron_source",
        "occupation_convention",
        "electronic_temperature_k",
        "source_provenance",
        "weight_semantics",
    ],
)
def test_missing_flat_declaration_is_named_before_file_access(
    fixture_root, tmp_path, field
):
    from HamiltonIO.siesta.wfsx import MissingMetadata, SiestaWFSXParser

    metadata, _ = metadata_for(fixture_root / "scalar_nspin1")
    metadata.pop(field)
    absent = tmp_path / "not-opened.WFSX"

    with pytest.raises(MissingMetadata) as error:
        SiestaWFSXParser(absent, metadata)

    message = str(error.value).lower()
    assert field in message
    assert "supply" in message or "provenance" in message
    assert not absent.exists()


@pytest.mark.parametrize(
    ("fixture_name", "field", "value", "error_name", "diagnostic"),
    [
        ("scalar_nspin1", "gauge", "cartesian", "UnknownGauge", "orbital"),
        (
            "scalar_nspin1",
            "eigenvalue_reference",
            "relative-to-fermi",
            "InconsistentMetadata",
            "absolute-ev",
        ),
        (
            "scalar_nspin1",
            "weight_semantics",
            "unknown",
            "InvalidKWeights",
            "selected-list",
        ),
        (
            "noncollinear_nspin4_full",
            "spinor_layout",
            "blocked",
            "UnsupportedSpinMode",
            "interleaved",
        ),
    ],
)
def test_contradictory_flat_declaration_is_rejected_before_file_access(
    fixture_root, tmp_path, fixture_name, field, value, error_name, diagnostic
):
    from HamiltonIO.siesta.wfsx import (
        InconsistentMetadata,
        InvalidKWeights,
        SiestaWFSXParser,
        UnknownGauge,
        UnsupportedSpinMode,
    )

    error_types = {
        "InconsistentMetadata": InconsistentMetadata,
        "InvalidKWeights": InvalidKWeights,
        "UnknownGauge": UnknownGauge,
        "UnsupportedSpinMode": UnsupportedSpinMode,
    }
    metadata, _ = metadata_for(fixture_root / fixture_name)
    metadata[field] = value
    absent = tmp_path / "not-opened.WFSX"

    with pytest.raises(error_types[error_name]) as error:
        SiestaWFSXParser(absent, metadata)

    message = str(error.value).lower()
    assert field.replace("_", " ") in message or field in message
    assert diagnostic in message
    assert not absent.exists()


@pytest.mark.parametrize("field", ["atom_symbols", "orbital_names_by_atom"])
def test_wfsx_basis_must_match_the_ordered_metadata(fixture_root, tmp_path, field):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import InconsistentMetadata, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, "scalar_nspin1")
    if field == "atom_symbols":
        metadata[field][0] = "X"
    else:
        metadata[field][0][0] = "not-an-oxygen-orbital"

    with pytest.raises(InconsistentMetadata) as error:
        with SiestaWFSXParser(source, metadata).open():
            pytest.fail("contradictory AO metadata was accepted")

    message = str(error.value).lower()
    assert "basis" in message
    assert "order" in message or "ordered" in message


def test_wfsx_spin_count_must_match_the_metadata(fixture_root, tmp_path):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser, UnsupportedSpinMode

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    scalar_metadata, _ = metadata_for(fixture_root / "scalar_nspin1")
    metadata["nspin"] = scalar_metadata["nspin"]
    metadata["spinor_layout"] = scalar_metadata["spinor_layout"]

    with pytest.raises(UnsupportedSpinMode) as error:
        with SiestaWFSXParser(source, metadata).open():
            pytest.fail("contradictory spin metadata was accepted")

    message = str(error.value).lower()
    assert "nspin" in message
    assert "correct" in message or "metadata" in message


@pytest.mark.parametrize(
    ("fixture_name", "declared_semantics"),
    [
        ("collinear_nspin2_full", "scf-folded"),
        ("collinear_nspin2_reduced", "selected-list"),
    ],
)
def test_wfsx_weights_must_match_declared_semantics(
    fixture_root, tmp_path, fixture_name, declared_semantics
):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import InvalidKWeights, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, fixture_name)
    metadata["weight_semantics"] = declared_semantics

    with pytest.raises(InvalidKWeights) as error:
        with SiestaWFSXParser(source, metadata).open():
            pytest.fail("contradictory WFSX weight semantics were accepted")

    message = str(error.value).lower()
    assert "weight" in message or "selected-list" in message or "scf-folded" in message
    assert "require" in message or "sum" in message or "unit" in message


def test_wfsx_energies_subtract_the_producer_fermi_energy_once(fixture_root, tmp_path):
    sisl = pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, "scalar_nspin1")
    raw_reader = sisl.get_sile(
        str(source), lattice=sisl.Lattice(metadata["cell_angstrom"])
    )
    raw_states = raw_reader.yield_eigenstate()
    try:
        raw_energies = next(raw_states).eig.copy()
    finally:
        raw_states.close()

    with SiestaWFSXParser(source, metadata).open() as stream:
        block = next(stream.iter_eigenstates())

    np.testing.assert_allclose(
        block.eigenvalues,
        raw_energies - metadata["fermi_energy_ev"],
        atol=1e-12,
        rtol=0,
    )


def _rewrite_wfsx_records(path: Path, update_records):
    scipy_io = pytest.importorskip("scipy.io")
    records = []
    with scipy_io.FortranFile(path, "r") as stream:
        while True:
            try:
                records.append(stream.read_record(np.uint8))
            except scipy_io.FortranEOFError:
                break
    update_records(records)
    with scipy_io.FortranFile(path, "w") as stream:
        for record in records:
            stream.write_record(record)


def test_band_filtered_export_is_rejected_before_streaming(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import IncompleteSpectrum, SiestaWFSXParser

    source, metadata, manifest = _copy_fixture_wfsx(
        fixture_root, tmp_path, "scalar_nspin1"
    )
    no_u = manifest["states"]["no_u"]
    nk = manifest["states"]["nk"]

    def omit_last_band(records):
        # Test-only Fortran payload surgery: retain a valid 17-state export
        # of the original 18-orbital basis, with each group count corrected.
        filtered = records[:4]
        cursor = 4
        for _ in range(nk):
            header = records[cursor : cursor + 3]
            assert [record.nbytes for record in header] == [36, 4, 4]
            assert header[2].view(np.int32)[0] == no_u
            header[2].view(np.int32)[0] = no_u - 1
            filtered.extend(header)
            filtered.extend(records[cursor + 3 : cursor + 3 + 3 * (no_u - 1)])
            cursor += 3 + 3 * no_u
        assert cursor == len(records)
        records[:] = filtered

    _rewrite_wfsx_records(source, omit_last_band)
    reader = sisl.get_sile(str(source), lattice=sisl.Lattice(metadata["cell_angstrom"]))
    np.testing.assert_array_equal(reader.read_info()[2], np.full((1, nk), no_u - 1))
    raw = reader.yield_eigenstate()
    try:
        assert next(raw).state.shape == (no_u - 1, no_u)
    finally:
        raw.close()
    with pytest.raises(IncompleteSpectrum, match="filters"):
        with SiestaWFSXParser(source, metadata).open():
            pytest.fail("a filtered, non-square spectrum was accepted")


def _assert_actionable_record_error(error, field):
    message = str(error.value).lower()
    assert "record" in message
    assert field in message
    assert any(
        remedy in message
        for remedy in ("re-export", "reexport", "remove filters", "correct")
    )


def test_duplicate_full_state_id_is_rejected_with_record_guidance(
    fixture_root, tmp_path
):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import IncompleteSpectrum, SiestaWFSXParser

    source, metadata, manifest = _copy_fixture_wfsx(
        fixture_root, tmp_path, "scalar_nspin1"
    )
    no_u = manifest["states"]["no_u"]
    expected = np.arange(1, no_u + 1, dtype=np.int32)

    def duplicate_state_id(records):
        integer_records = [
            index for index, record in enumerate(records) if record.nbytes == 4
        ]
        integer_values = np.array(
            [records[index].view(np.int32)[0] for index in integer_records],
            dtype=np.int32,
        )
        starts = [
            offset
            for offset in range(len(integer_values) - no_u + 1)
            if np.array_equal(integer_values[offset : offset + no_u], expected)
        ]
        assert len(starts) == len(manifest["states"]["groups"])
        first_id = integer_records[starts[0]]
        second_id = integer_records[starts[0] + 1]
        records[second_id].view(np.int32)[0] = records[first_id].view(np.int32)[0]

    _rewrite_wfsx_records(source, duplicate_state_id)

    with pytest.raises(IncompleteSpectrum) as error:
        with SiestaWFSXParser(source, metadata).open() as stream:
            next(stream.iter_eigenstates())

    _assert_actionable_record_error(error, "state id")


def _open_descriptors_for(path: Path):
    descriptor_dir = Path("/proc/self/fd")
    if not descriptor_dir.is_dir():
        pytest.skip("This platform does not expose process file descriptors in /proc")
    expected = str(path.resolve())
    opened = []
    for descriptor in descriptor_dir.iterdir():
        try:
            target = os.readlink(descriptor)
        except OSError:
            continue
        if target == expected:
            opened.append(descriptor.name)
    return opened


def test_repeated_early_exit_closes_the_wfsx_handle_and_allows_reopen(
    fixture_root, tmp_path
):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import InconsistentMetadata, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, "scalar_nspin1")

    for _ in range(3):
        with SiestaWFSXParser(source, metadata).open() as stream:
            iterator = stream.iter_eigenstates()
            next(iterator)
            assert _open_descriptors_for(source)
        assert not _open_descriptors_for(source)
        with pytest.raises(InconsistentMetadata):
            stream.iter_eigenstates()


def test_nonfinite_coefficient_error_closes_handle_and_allows_reopen(
    fixture_root, tmp_path
):
    pytest.importorskip("sisl")
    from HamiltonIO.siesta.wfsx import IncompleteSpectrum, SiestaWFSXParser

    source, metadata, manifest = _copy_fixture_wfsx(
        fixture_root, tmp_path, "scalar_nspin1"
    )
    no_u = manifest["states"]["no_u"]

    def make_second_kpoint_nonfinite(records):
        coefficient_records = [
            record
            for record in records
            if record.nbytes == no_u * np.dtype(np.complex64).itemsize
        ]
        assert len(coefficient_records) == len(manifest["states"]["groups"]) * no_u
        coefficient_records[no_u].view(np.float32)[0] = np.nan

    _rewrite_wfsx_records(source, make_second_kpoint_nonfinite)
    parser = SiestaWFSXParser(source, metadata)

    for _ in range(2):
        with parser.open() as stream:
            iterator = stream.iter_eigenstates()
            next(iterator)
            assert _open_descriptors_for(source)
            with pytest.raises(IncompleteSpectrum) as error:
                next(iterator)
            _assert_actionable_record_error(error, "coefficient")
            assert not _open_descriptors_for(source)
        assert not _open_descriptors_for(source)


@pytest.mark.parametrize("version", [2, "1", True])
def test_unsupported_metadata_schema_is_rejected_before_file_access(
    fixture_root, tmp_path, version
):
    from HamiltonIO.siesta.wfsx import InconsistentMetadata, SiestaWFSXParser

    metadata, _ = metadata_for(fixture_root / "scalar_nspin1")
    metadata["schema_version"] = version
    with pytest.raises(InconsistentMetadata, match="schema_version"):
        SiestaWFSXParser(tmp_path / "absent.WFSX", metadata)


@pytest.mark.parametrize("weight", [float("nan"), -1.0, 2.0])
def test_every_collinear_channel_weight_is_validated(fixture_root, tmp_path, weight):
    from HamiltonIO.siesta.wfsx import InvalidKWeights, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )

    def corrupt_first_channel(records):
        header = next(record for record in records if record.nbytes == 36)
        np.frombuffer(header, dtype=np.float64, count=1, offset=28)[0] = weight

    _rewrite_wfsx_records(source, corrupt_first_channel)
    # sisl's header projection keeps only the second spin's weight.
    reader = sisl.get_sile(str(source), lattice=sisl.Lattice(metadata["cell_angstrom"]))
    np.testing.assert_array_equal(reader.read_info()[1], np.ones(5))
    with pytest.raises(InvalidKWeights) as error:
        with SiestaWFSXParser(source, metadata).open() as stream:
            next(stream.iter_eigenstates())
    _assert_actionable_record_error(error, "weight")
    assert not _open_descriptors_for(source)


def test_native_stored_spin_failure_has_an_owned_category(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import IncompleteSpectrum, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )

    def corrupt_stored_spin(records):
        index = next(
            index for index, record in enumerate(records) if record.nbytes == 36
        )
        spin = records[index + 1].view(np.int32)
        assert spin.tolist() == [1]
        spin[0] = 3

    _rewrite_wfsx_records(source, corrupt_stored_spin)
    with pytest.raises(IncompleteSpectrum) as error:
        with SiestaWFSXParser(source, metadata).open() as stream:
            next(stream.iter_eigenstates())
    assert error.value.__cause__ is not None
    assert source.name in str(error.value)
    _assert_actionable_record_error(error, "spin")
    assert not _open_descriptors_for(source)


def test_native_header_read_failure_has_an_owned_category(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import IncompleteSpectrum, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, "scalar_nspin1")
    source.write_bytes(source.read_bytes()[:16])
    with pytest.raises(IncompleteSpectrum) as error:
        with SiestaWFSXParser(source, metadata).open():
            pytest.fail("truncated header was accepted")
    assert error.value.__cause__ is not None
    assert source.name in str(error.value)
    assert "header" in str(error.value).lower()
    assert not _open_descriptors_for(source)


def test_cancel_before_first_next_allows_a_new_iterator(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(fixture_root, tmp_path, "scalar_nspin1")
    with SiestaWFSXParser(source, metadata).open() as stream:
        cancelled = stream.iter_eigenstates()
        cancelled.close()
        iterator = stream.iter_eigenstates()
        assert next(iterator).original_index == 0
        iterator.close()
        assert next(stream.iter_eigenstates()).original_index == 0
    assert not _open_descriptors_for(source)
