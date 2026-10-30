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


def test_coordinate_map_aligns_collinear_channels_and_wrapped_requests(
    fixture_root, tmp_path
):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    points = np.array([point["fractional"] for point in fixture["kpoints"]["points"]])
    requested = points[[4, 0, 3, 1, 2]] + [1, -2, 3]
    mesh = {"kpoints": requested, "weights": np.full(5, 0.2)}
    with SiestaWFSXParser(source, metadata).open(mesh) as stream:
        blocks = list(stream.iter_eigenstates())
        mapping = stream.map
        np.testing.assert_array_equal(
            mapping.record_indices, [[8, 9], [0, 1], [6, 7], [2, 3], [4, 5]]
        )
        assert not mapping.inverted.any()
        np.testing.assert_allclose(mapping.mesh.kpoints, requested, atol=0, rtol=0)
        np.testing.assert_array_equal(mapping.mesh.weights, [0.2] * 5)
        for slot, original_k in enumerate([4, 0, 3, 1, 2]):
            for spin in (0, 1):
                block = blocks[mapping.record_indices[slot, spin]]
                assert block.spin == spin
                np.testing.assert_array_equal(block.kpoint, points[original_k])
        with pytest.raises(ValueError):
            mapping.record_indices[0, 0] = 0


def test_folded_scalar_map_preserves_full_and_subset_quadrature(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import InvalidKWeights, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_reduced"
    )
    points = np.array(
        [row["selected_fractional"] for row in fixture["kpoints"]["fold_map"]]
    )
    original = {"kpoints": points, "weights": np.full(5, 0.2)}
    metadata["scf_mesh"] = original
    with SiestaWFSXParser(source, metadata).open(
        original, reduce_scalar=True
    ) as stream:
        mapping = stream.map
        np.testing.assert_array_equal(
            mapping.record_indices, [[0, 1], [2, 3], [4, 5], [2, 3], [4, 5]]
        )
        np.testing.assert_array_equal(
            mapping.inverted[:, 0], [False, False, False, True, True]
        )
        assert len(mapping.representative_kpoints) == 3
        assert mapping.symmetry_provenance == "declaration-only"
        np.testing.assert_array_equal(mapping.mesh.weights, [0.2] * 5)
    subset = {"kpoints": points[[1, 3]], "weights": [0.5, 0.5]}
    with SiestaWFSXParser(source, metadata).open(subset, reduce_scalar=True) as stream:
        np.testing.assert_array_equal(stream.map.mesh.weights, [0.5, 0.5])
        assert len(stream.map.representative_kpoints) == 1

    # Wrong original cardinalities still sum to one; a subset cannot hide them.
    def change_folded_weights(records):
        stride = 3 + 3 * fixture["states"]["no_u"]
        for ik, weight in enumerate([0.4, 0.2, 0.4]):
            for spin in (0, 1):
                records[4 + (2 * ik + spin) * stride][4:].view(np.float64)[3] = weight

    _rewrite_wfsx_records(source, change_folded_weights)
    with pytest.raises(InvalidKWeights):
        with SiestaWFSXParser(source, metadata).open(subset):
            pytest.fail("subset concealed wrong original folded cardinalities")


def _permute_wfsx_k_groups(path, fixture, order):
    nch = 2 if fixture["spin"]["nspin"] == 2 else 1
    nbasis = fixture["states"]["no_u"] * (
        2 if fixture["spin"]["nspin"] in (4, 8) else 1
    )
    stride = 3 + 3 * nbasis

    def reorder(records):
        groups = [
            records[4 + ik * nch * stride : 4 + (ik + 1) * nch * stride]
            for ik in range(len(order))
        ]
        output = records[:4]
        for new_index, old_index in enumerate(order):
            group = groups[old_index]
            for spin in range(nch):
                group[spin * stride][:4].view(np.int32)[0] = new_index + 1
            output.extend(group)
        records[:] = output

    _rewrite_wfsx_records(path, reorder)


def _stage_mapped_operators(parser, mesh, reduce_scalar):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    assert isinstance(parser, SiestaWFSXParser)
    operators = {}
    with parser.open(mesh, reduce_scalar=reduce_scalar) as stream:
        mapping = stream.map
        for block in stream.iter_eigenstates():
            if block.representative_index is None:
                continue
            c = block.coefficients.conj() if block.conjugated else block.coefficients
            dual = np.linalg.solve(c, np.eye(len(c))).conj().T
            pair = ((dual * block.eigenvalues) @ dual.conj().T, dual @ dual.conj().T)
            key = (block.representative_index, block.spin)
            if block.stage:
                assert key not in operators
                operators[key] = pair
            else:
                for actual, expected in zip(pair, operators[key]):
                    np.testing.assert_allclose(actual, expected, atol=2e-5, rtol=1e-5)
        aligned = []
        for slot, representative in enumerate(mapping.representative_indices):
            channel_operators = []
            for spin in stream.channels:
                pair = operators[(representative, spin)]
                channel_operators.append(
                    [
                        matrix.conj()
                        if mapping.representative_inverted[slot]
                        else matrix
                        for matrix in pair
                    ]
                )
            aligned.append(channel_operators)
    return np.array(aligned), mapping


def test_shuffled_full_and_folded_scalar_operator_maps_agree(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    full_dir, reduced_dir = tmp_path / "full", tmp_path / "reduced"
    full_dir.mkdir()
    reduced_dir.mkdir()
    full, full_metadata, full_fixture = _copy_fixture_wfsx(
        fixture_root, full_dir, "collinear_nspin2_full"
    )
    reduced, reduced_metadata, reduced_fixture = _copy_fixture_wfsx(
        fixture_root, reduced_dir, "collinear_nspin2_reduced"
    )
    points = np.array(
        [point["fractional"] for point in full_fixture["kpoints"]["points"]]
    )
    original = {"kpoints": points, "weights": [0.2] * 5}
    reduced_metadata["scf_mesh"] = original
    # First validate original full-SCF unit cardinality, then internally reduce.
    full_metadata["weight_semantics"] = "scf-folded"
    full_metadata["scf_mesh"] = original

    def uniform_weights(records):
        stride = 3 + 3 * full_fixture["states"]["no_u"]
        for record in range(10):
            records[4 + record * stride][4:].view(np.float64)[3] = 0.2

    _rewrite_wfsx_records(full, uniform_weights)
    _permute_wfsx_k_groups(full, full_fixture, [3, 0, 4, 2, 1])
    _permute_wfsx_k_groups(reduced, reduced_fixture, [2, 0, 1])
    mesh = {"kpoints": points[[2, 4, 0, 3, 1]] + [2, 0, -1], "weights": [0.2] * 5}
    full_ops, full_map = _stage_mapped_operators(
        SiestaWFSXParser(full, full_metadata), mesh, True
    )
    reduced_ops, reduced_map = _stage_mapped_operators(
        SiestaWFSXParser(reduced, reduced_metadata), mesh, True
    )
    np.testing.assert_allclose(reduced_ops, full_ops, atol=2e-5, rtol=1e-5)
    assert (
        len(full_map.representative_kpoints)
        == len(reduced_map.representative_kpoints)
        == 3
    )
    assert full_map.requires_operator_validation
    assert not reduced_map.requires_operator_validation


def test_spinor_map_never_completes_missing_inverse_records(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import (
        MissingKPoint,
        SiestaWFSXParser,
        UnsupportedSpinMode,
    )

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "noncollinear_nspin4_full"
    )
    points = np.array([row["fractional"] for row in fixture["kpoints"]["points"]])
    original = {"kpoints": points, "weights": [0.2] * 5}
    metadata["scf_mesh"] = original
    with pytest.raises(UnsupportedSpinMode):
        with SiestaWFSXParser(source, metadata).open(original, reduce_scalar=True):
            pytest.fail("spinor scalar reduction accepted")
    # Coordinate-only test mutation: move one full spinor record away, retaining
    # every state. This is not claimed to be a new physical producer calculation.
    stride = 3 + 3 * 2 * fixture["states"]["no_u"]

    def move_record(records):
        records[4][4:].view(np.float64)[2] += 0.001

    _rewrite_wfsx_records(source, move_record)
    metadata["weight_semantics"] = "selected-list"

    def selected_weights(records):
        for ik in range(5):
            records[4 + ik * stride][4:].view(np.float64)[3] = 1.0

    _rewrite_wfsx_records(source, selected_weights)
    with pytest.raises(MissingKPoint):
        with SiestaWFSXParser(source, metadata).open(original):
            pytest.fail("spinor inverse reconstruction accepted")


@pytest.mark.parametrize(
    "condition",
    ["absent", "real_hamiltonian", "no_soc", "no_orbital_field", "no_spin_spiral"],
)
def test_scalar_inverse_requires_every_symmetry_declaration(
    fixture_root, tmp_path, condition
):
    from HamiltonIO.siesta.wfsx import MissingMetadata, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_reduced"
    )
    mesh = {
        "kpoints": [
            row["selected_fractional"] for row in fixture["kpoints"]["fold_map"]
        ],
        "weights": [0.2] * 5,
    }
    metadata["scf_mesh"] = mesh
    if condition == "absent":
        metadata.pop("scalar_symmetry")
    else:
        metadata["scalar_symmetry"][condition] = False
    with pytest.raises(MissingMetadata, match="scalar_symmetry"):
        with SiestaWFSXParser(source, metadata).open(mesh):
            pytest.fail("undeclared scalar symmetry accepted")
    assert not _open_descriptors_for(source)


@pytest.mark.parametrize(
    "points,weights,category",
    [
        ([[0, 0, 0], [1, 0, 0]], [0.5, 0.5], "AmbiguousKPoint"),
        ([[0, 0, 0], [0, 0, 0.5e-8]], [0.5, 0.5], "AmbiguousKPoint"),
        ([[0, 0, 0], [0, 0, 0.2]], [0.2, 0.8], "InvalidKWeights"),
        ([[0, 0, 0.137]], [1.0], "MissingKPoint"),
    ],
)
def test_map_refuses_ambiguous_missing_or_nonuniform_requested_domain(
    fixture_root, tmp_path, points, weights, category
):
    import HamiltonIO.siesta.wfsx as api

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    with pytest.raises(getattr(api, category)):
        with api.SiestaWFSXParser(source, metadata).open(
            {"kpoints": points, "weights": weights}
        ):
            pytest.fail("invalid requested quadrature accepted")
    assert not _open_descriptors_for(source)


def test_folded_mapping_requires_original_scf_domain(fixture_root, tmp_path):
    from HamiltonIO.siesta.wfsx import MissingMetadata, SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_reduced"
    )
    with pytest.raises(MissingMetadata, match="scf_mesh"):
        with SiestaWFSXParser(source, metadata).open(
            {"kpoints": [[0, 0, 0]], "weights": [1.0]}
        ):
            pytest.fail("requested subset substituted for original SCF domain")


@pytest.mark.parametrize("offset", [0, 0.5e-8, 1.5e-8])
def test_duplicate_and_ambiguous_export_coordinates_are_rejected(
    fixture_root, tmp_path, offset
):
    from HamiltonIO.siesta.wfsx import AmbiguousKPoint, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    stride = 3 + 3 * fixture["states"]["no_u"]
    cell_z = metadata["cell_angstrom"][2][2]
    # Cartesian header coordinate conversion only; no physical operator claim.
    from sisl.unit.siesta import unit_convert

    cart_delta = offset * 2 * np.pi / (cell_z * unit_convert("Ang", "Bohr"))

    def near_duplicate(records):
        first = records[4][4:].view(np.float64)[:3].copy()
        for spin in (0, 1):
            target = records[4 + (2 + spin) * stride][4:].view(np.float64)
            target[:3] = first
            target[2] += cart_delta

    _rewrite_wfsx_records(source, near_duplicate)
    original_point = fixture["kpoints"]["points"][0]["fractional"]
    requested = np.array(original_point) + [0, 0, offset / 2]
    with pytest.raises(AmbiguousKPoint):
        with SiestaWFSXParser(source, metadata).open(
            {"kpoints": [requested], "weights": [1.0]}
        ):
            pytest.fail("ambiguous exported coordinates accepted")


@pytest.mark.parametrize(
    "selected,expected_representatives", [([0], 1), ([1, 3], 1), ([1, 2], 2)]
)
def test_gamma_closed_and_nonclosed_subsets_never_extend_requested_domain(
    fixture_root, tmp_path, selected, expected_representatives
):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    points = np.array([row["fractional"] for row in fixture["kpoints"]["points"]])
    mesh = {
        "kpoints": points[selected],
        "weights": np.full(len(selected), 1 / len(selected)),
    }
    with SiestaWFSXParser(source, metadata).open(mesh, reduce_scalar=True) as stream:
        np.testing.assert_array_equal(stream.map.mesh.kpoints, mesh["kpoints"])
        np.testing.assert_array_equal(stream.map.mesh.weights, mesh["weights"])
        assert len(stream.map.representative_kpoints) == expected_representatives
        assert len(stream.map.record_indices) == len(selected)


def test_full_spinor_permuted_map_preserves_native_operators(
    fixture_root, tmp_path, monkeypatch
):
    from HamiltonIO.siesta.sisl_wrapper import SislParser
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "noncollinear_nspin4_full"
    )
    points = np.array([row["fractional"] for row in fixture["kpoints"]["points"]])
    metadata["scf_mesh"] = {"kpoints": points, "weights": [0.2] * 5}
    _permute_wfsx_k_groups(source, fixture, [3, 1, 4, 0, 2])
    mesh = {"kpoints": points[[2, 4, 0, 3, 1]], "weights": [0.2] * 5}
    ham = sisl.get_sile(
        str(fixture_root / "noncollinear_nspin4_full" / fixture["files"]["hsx"])
    ).read_hamiltonian()

    def forbidden(*args, **kwargs):
        pytest.fail("mapped import attempted ordinary parsing or diagonalization")

    import scipy.linalg

    for module in (np.linalg, scipy.linalg):
        for name in ("eig", "eigh", "eigvals", "eigvalsh"):
            monkeypatch.setattr(module, name, forbidden)
    monkeypatch.setattr(SislParser, "__init__", forbidden)
    real_get_sile = sisl.get_sile

    def wfsx_only(path, *args, **kwargs):
        assert Path(path).resolve() == source
        return real_get_sile(path, *args, **kwargs)

    monkeypatch.setattr(sisl, "get_sile", wfsx_only)
    operators, mapping = _stage_mapped_operators(
        SiestaWFSXParser(source, metadata), mesh, False
    )
    assert not mapping.inverted.any()
    assert not mapping.representative_inverted.any()
    assert len(mapping.representative_kpoints) == 5
    for slot, point in enumerate(mesh["kpoints"]):
        np.testing.assert_allclose(
            operators[slot, 0, 0],
            ham.Hk(k=point.copy(), gauge="R", format="array"),
            atol=2e-5,
            rtol=1e-5,
        )
        np.testing.assert_allclose(
            operators[slot, 0, 1],
            ham.Sk(k=point.copy(), gauge="R", format="array"),
            atol=2e-5,
            rtol=1e-5,
        )


def test_nonzero_self_inverse_coordinate_is_not_doubled(fixture_root, tmp_path):
    from sisl.unit.siesta import unit_convert

    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    stride = 3 + 3 * fixture["states"]["no_u"]
    cart_z = (
        0.5
        * 2
        * np.pi
        / (metadata["cell_angstrom"][2][2] * unit_convert("Ang", "Bohr"))
    )

    # Synthetic coordinate-only header edge: test reciprocal matching/counting,
    # not the physical operator at this new coordinate.
    def half_coordinate(records):
        for spin in (0, 1):
            records[4 + (4 + spin) * stride][4:].view(np.float64)[:3] = [0, 0, cart_z]

    _rewrite_wfsx_records(source, half_coordinate)
    mesh = {"kpoints": [[0, 0, -0.5]], "weights": [1.0]}
    with SiestaWFSXParser(source, metadata).open(mesh, reduce_scalar=True) as stream:
        assert stream.map.record_indices.tolist() == [[4, 5]]
        assert len(stream.map.representative_kpoints) == 1
        assert not stream.map.representative_inverted.any()
        assert not stream.map.requires_operator_validation
        np.testing.assert_array_equal(stream.map.mesh.weights, [1.0])


def test_review_mixed_closure_disables_optional_internal_reduction(
    fixture_root, tmp_path
):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, _ = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    mesh = {"kpoints": [[0, 0, 0.2], [0, 0, -0.2], [0, 0, 0.4]], "weights": [1 / 3] * 3}
    with SiestaWFSXParser(source, metadata).open(mesh, reduce_scalar=True) as stream:
        assert len(stream.map.representative_kpoints) == 3
        assert not stream.map.requires_operator_validation
        np.testing.assert_array_equal(stream.map.mesh.kpoints, mesh["kpoints"])
        np.testing.assert_array_equal(stream.map.mesh.weights, mesh["weights"])


@pytest.mark.parametrize("domain", ["requested", "scf"])
def test_review_total_quadrature_weight_is_checked(fixture_root, tmp_path, domain):
    from HamiltonIO.siesta.wfsx import InvalidKWeights, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "scalar_nspin1"
    )
    points = [row["fractional"] for row in fixture["kpoints"]["points"]]
    mesh = {"kpoints": points, "weights": [0.2] * 5}
    metadata["scf_mesh"] = dict(mesh)
    if domain == "requested":
        mesh["weights"] = [0.200000005] * 5
    else:
        metadata["scf_mesh"]["weights"] = [0.200000005] * 5
    with pytest.raises(InvalidKWeights):
        with SiestaWFSXParser(source, metadata).open(mesh):
            pytest.fail("aggregate normalization outside 1e-8 was accepted")


@pytest.mark.parametrize(
    "fixture_name", ["collinear_nspin2_full", "noncollinear_nspin4_full"]
)
def test_review_repeated_record_transform_assignment_is_ambiguous(
    fixture_root, tmp_path, fixture_name
):
    from HamiltonIO.siesta.wfsx import AmbiguousKPoint, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(fixture_root, tmp_path, fixture_name)
    points = [row["fractional"] for row in fixture["kpoints"]["points"]]
    if metadata["weight_semantics"] == "scf-folded":
        metadata["scf_mesh"] = {"kpoints": points, "weights": [0.2] * 5}
    metadata["scalar_symmetry"] = {}
    mesh = {"kpoints": [[0, 0, 0.75e-8], [0, 0, -0.75e-8]], "weights": [0.5, 0.5]}
    with pytest.raises(AmbiguousKPoint):
        with SiestaWFSXParser(source, metadata).open(mesh):
            pytest.fail("two direct requests silently shared a single record")


@pytest.mark.parametrize("order", [[1, 2, 0], [1, 0, 2], [0, 1, 2]])
def test_review_overlapping_inverse_neighborhoods_are_ambiguous(
    fixture_root, tmp_path, order
):
    from sisl.unit.siesta import unit_convert

    from HamiltonIO.siesta.wfsx import AmbiguousKPoint, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    z = np.array([0.2, -0.2 + 0.75e-8, -0.2 - 0.75e-8, 0.33, 0.45])
    stride = 3 + 3 * fixture["states"]["no_u"]
    cart = (
        z * 2 * np.pi / (metadata["cell_angstrom"][2][2] * unit_convert("Ang", "Bohr"))
    )

    # Synthetic coordinate-only stress case; no physical operator claim.
    def overlap(records):
        for ik in range(5):
            for spin in (0, 1):
                records[4 + (2 * ik + spin) * stride][4:].view(np.float64)[:3] = [
                    0,
                    0,
                    cart[ik],
                ]

    _rewrite_wfsx_records(source, overlap)
    mesh = {"kpoints": [[0, 0, z[index]] for index in order], "weights": [1 / 3] * 3}
    with pytest.raises(AmbiguousKPoint):
        with SiestaWFSXParser(source, metadata).open(mesh, reduce_scalar=True):
            pytest.fail("overlapping inverse groups accepted")


@pytest.mark.parametrize("where", ["requested", "exported"])
def test_review_tiny_negative_gamma_coordinate_matches_periodically(
    fixture_root, tmp_path, where
):
    from HamiltonIO.siesta.wfsx import SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    point = [-1e-20, 0, 0] if where == "requested" else [0, 0, 0]
    if where == "exported":
        stride = 3 + 3 * fixture["states"]["no_u"]

        def tiny_negative(records):
            for spin in (0, 1):
                records[4 + spin * stride][4:].view(np.float64)[0] = -1e-20

        _rewrite_wfsx_records(source, tiny_negative)
    mesh = {"kpoints": [point], "weights": [1.0]}
    with SiestaWFSXParser(source, metadata).open(mesh) as stream:
        np.testing.assert_array_equal(stream.map.record_indices, [[0, 1]])
        np.testing.assert_array_equal(stream.map.mesh.kpoints, [point])
        assert not stream.map.inverted.any()


@pytest.mark.parametrize("reduce_scalar", [False, True])
def test_review_source_equivalence_must_agree_with_requested_inverse_orbits(
    fixture_root, tmp_path, reduce_scalar
):
    from itertools import permutations

    from sisl.unit.siesta import unit_convert

    from HamiltonIO.siesta.wfsx import AmbiguousKPoint, SiestaWFSXParser

    source, metadata, fixture = _copy_fixture_wfsx(
        fixture_root, tmp_path, "collinear_nspin2_full"
    )
    source_z = np.array([0.2, -0.199999993, 0.200000025, 0.33, 0.45])
    requested_z = np.array([0.199999993, -0.199999993, -0.200000007, 0.200000016])
    stride = 3 + 3 * fixture["states"]["no_u"]
    cart = (
        source_z
        * 2
        * np.pi
        / (metadata["cell_angstrom"][2][2] * unit_convert("Ang", "Bohr"))
    )

    # Synthetic tolerance-edge header coordinates. Complete original states
    # are retained, but no physical operator is claimed at these new points.
    def disagreeing_orbits(records):
        for ik in range(5):
            for spin in (0, 1):
                records[4 + (2 * ik + spin) * stride][4:].view(np.float64)[:3] = [
                    0,
                    0,
                    cart[ik],
                ]

    _rewrite_wfsx_records(source, disagreeing_orbits)
    parser = SiestaWFSXParser(source, metadata)
    for order in permutations(range(4)):
        mesh = {
            "kpoints": [[0, 0, requested_z[index]] for index in order],
            "weights": [0.25] * 4,
        }
        with pytest.raises(AmbiguousKPoint):
            with parser.open(mesh, reduce_scalar=reduce_scalar):
                pytest.fail(
                    f"inconsistent source/requested orbits accepted for {order}"
                )
