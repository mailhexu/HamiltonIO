"""Stream complete SIESTA WFSX states without reading a Hamiltonian.

The reader originated in commit c3139b18b0251825322356f874c1f0fd998e66e9.
Metadata is explicit: WFSX does not contain a cell, positions or Fermi level.
Energies on disk are absolute eV, not Fermi-shifted. No coefficient is
Euclidean-normalized. See ``docs/src/siesta.md`` for the public contract.
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from inspect import GEN_CLOSED, getgeneratorstate
from pathlib import Path
from types import MappingProxyType
from typing import Any, Mapping

import numpy as np


class WFSXError(ValueError):
    """Invalid or unsupported complete-spectrum input."""


class MissingMetadata(WFSXError):
    """Supply the named explicit metadata field and its provenance."""


class InconsistentMetadata(WFSXError):
    """Correct inconsistent structure, basis or record declarations."""


class IncompleteSpectrum(WFSXError):
    """Export every AO-space state, without band or energy filtering."""


class MissingKPoint(WFSXError):
    """Export the missing requested coordinate and scalar spin channel."""


class AmbiguousKPoint(WFSXError):
    """Remove duplicate or ambiguously matching coordinate/spin records."""


class InvalidKWeights(WFSXError):
    """Supply the original integration mesh and correct weight semantics."""


class UnsupportedSpinMode(WFSXError):
    """Use scalar, independent collinear, or full interleaved spinor data."""


class UnsupportedOperatorMode(WFSXError):
    """Use an ordinary operator-bearing input for operator modifications."""


class UnknownGauge(WFSXError):
    """Supply supported SIESTA orbital-gauge coefficients."""


class SingularEigenbasis(WFSXError):
    """Export a complete well-conditioned normalized coefficient basis."""


def _required(data: Mapping[str, Any], field: str) -> Any:
    if field not in data or data[field] is None:
        raise MissingMetadata(
            f"{field}: supply explicit WFSX metadata; no H/S fallback"
        )
    return data[field]


def _text(data: Mapping[str, Any], field: str) -> str:
    value = _required(data, field)
    if not isinstance(value, str) or not value.strip():
        raise MissingMetadata(f"{field}: supply a nonempty value and provenance")
    return value


def _array(value: Any, shape: tuple[int, ...], field: str) -> np.ndarray:
    try:
        array = np.array(value, dtype=float, copy=True)
    except (TypeError, ValueError) as error:
        raise InconsistentMetadata(f"{field}: expected finite shape {shape}") from error
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise InconsistentMetadata(f"{field}: expected finite shape {shape}")
    array.flags.writeable = False
    return array


@dataclass(frozen=True)
class WFSXMetadata:
    """Hamiltonian-independent structure, energy and provenance declarations.

    Use :meth:`from_mapping` for JSON-compatible inputs. Arrays and nested
    sequences are copied once and made immutable; no eigenstates are retained.
    """

    schema_version: int
    cell_angstrom: np.ndarray
    positions_angstrom: np.ndarray
    atom_symbols: tuple[str, ...]
    orbital_names_by_atom: tuple[tuple[str, ...], ...]
    nspin: int
    fermi_energy_ev: float
    fermi_source: str
    electron_count: float
    electron_source: str
    occupation_convention: str
    electronic_temperature_k: float
    source_provenance: str
    weight_semantics: str
    gauge: str
    spinor_layout: str | None
    scalar_symmetry: Mapping[str, bool]

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> WFSXMetadata:
        if not isinstance(data, Mapping):
            raise MissingMetadata("metadata: supply WFSXMetadata or a mapping")
        schema_version = _required(data, "schema_version")
        if (
            not isinstance(schema_version, int)
            or isinstance(schema_version, bool)
            or schema_version != 1
        ):
            raise InconsistentMetadata(
                "schema_version: require supported integer version 1"
            )
        cell = _array(_required(data, "cell_angstrom"), (3, 3), "cell_angstrom")
        if abs(np.linalg.det(cell)) < 1e-12:
            raise InconsistentMetadata("cell_angstrom: lattice must be nonsingular")
        symbols = _required(data, "atom_symbols")
        if (
            not isinstance(symbols, (list, tuple))
            or not symbols
            or any(not isinstance(symbol, str) or not symbol for symbol in symbols)
        ):
            raise InconsistentMetadata("atom_symbols: supply the ordered atom symbols")
        symbols = tuple(symbols)
        positions = _array(
            _required(data, "positions_angstrom"),
            (len(symbols), 3),
            "positions_angstrom",
        )
        names = _required(data, "orbital_names_by_atom")
        if (
            not isinstance(names, (list, tuple))
            or len(names) != len(symbols)
            or any(
                not isinstance(atom, (list, tuple))
                or not atom
                or any(not isinstance(name, str) or not name for name in atom)
                for atom in names
            )
        ):
            raise InconsistentMetadata(
                "orbital_names_by_atom: supply the ordered AO map"
            )
        names = tuple(tuple(atom) for atom in names)
        nspin = _required(data, "nspin")
        if (
            isinstance(nspin, bool)
            or not isinstance(nspin, int)
            or nspin not in (1, 2, 4, 8)
        ):
            raise UnsupportedSpinMode(f"nspin={nspin!r}: require 1, 2, 4 or 8")
        layout = data.get("spinor_layout")
        if nspin in (4, 8) and layout != "interleaved":
            raise UnsupportedSpinMode(
                "spinor_layout: require interleaved AO up/down slots"
            )
        if nspin in (1, 2) and layout is not None:
            raise UnsupportedSpinMode(
                "spinor_layout: scalar channels have no spinor slots"
            )
        gauge = _text(data, "gauge")
        if gauge != "orbital":
            raise UnknownGauge(f"gauge={gauge!r}: require raw SIESTA orbital gauge")
        if _text(data, "eigenvalue_reference") != "absolute-eV":
            raise InconsistentMetadata(
                "eigenvalue_reference: require absolute-eV; Ef is subtracted once"
            )
        weight_semantics = _text(data, "weight_semantics")
        if weight_semantics not in ("selected-list", "scf-folded"):
            raise InvalidKWeights(
                "weight_semantics: require selected-list or scf-folded"
            )
        numeric = {}
        for field in ("fermi_energy_ev", "electron_count", "electronic_temperature_k"):
            value = _required(data, field)
            try:
                numeric[field] = float(value)
            except (TypeError, ValueError) as error:
                raise InconsistentMetadata(
                    f"{field}: require a finite number"
                ) from error
            if not np.isfinite(numeric[field]):
                raise InconsistentMetadata(f"{field}: require a finite number")
        if not 0 < numeric["electron_count"] <= 2 * sum(map(len, names)):
            raise InconsistentMetadata(
                "electron_count: outside the complete AO-space capacity"
            )
        if numeric["electronic_temperature_k"] < 0:
            raise InconsistentMetadata(
                "electronic_temperature_k: require nonnegative temperature"
            )
        occupation = _text(data, "occupation_convention")
        if occupation != "Fermi-Dirac":
            raise InconsistentMetadata(
                "occupation_convention: require Fermi-Dirac occupations"
            )
        symmetry = data.get("scalar_symmetry", {})
        if not isinstance(symmetry, Mapping) or any(
            not isinstance(key, str) or not isinstance(value, bool)
            for key, value in symmetry.items()
        ):
            raise InconsistentMetadata(
                "scalar_symmetry: require explicit boolean declarations"
            )
        return cls(
            schema_version,
            cell,
            positions,
            symbols,
            names,
            nspin,
            numeric["fermi_energy_ev"],
            _text(data, "fermi_source"),
            numeric["electron_count"],
            _text(data, "electron_source"),
            occupation,
            numeric["electronic_temperature_k"],
            _text(data, "source_provenance"),
            weight_semantics,
            gauge,
            layout,
            MappingProxyType(dict(symmetry)),
        )

    @property
    def no_u(self) -> int:
        return sum(map(len, self.orbital_names_by_atom))

    @property
    def nbasis(self) -> int:
        return self.no_u * (2 if self.nspin in (4, 8) else 1)


class SiestaWFSXParser:
    """Validate explicit metadata before opening any WFSX file."""

    def __init__(
        self, wfsx_path: str | Path, metadata: WFSXMetadata | Mapping[str, Any]
    ):
        self.wfsx_path = Path(wfsx_path)
        if isinstance(metadata, WFSXMetadata):
            metadata = {**vars(metadata), "eigenvalue_reference": "absolute-eV"}
        self.metadata = WFSXMetadata.from_mapping(metadata)

    @contextmanager
    def open(self):
        """Own a streaming source; context exit closes even a partial iterator."""
        source = WFSXSource(self.wfsx_path, self.metadata)
        try:
            yield source
        finally:
            source.close()


@dataclass(frozen=True)
class WFSXBlock:
    """One complete lattice-gauge AO-by-state record, owned by the caller."""

    original_index: int
    kpoint_index: int
    spin: int
    kpoint: np.ndarray
    source_weight: float
    state_ids: np.ndarray
    original_state_ids: np.ndarray
    eigenvalues: np.ndarray
    coefficients: np.ndarray
    coefficient_dtype: str
    energy_dtype: str


def _close_reader(reader) -> None:
    # sisl 0.16.2's public iterator closes on exhaustion/GeneratorExit, but not
    # on a read exception. Its binary Sile context has no closing __exit__.
    # Keep this narrow compatibility boundary here, never a binary decoder.
    if reader._fortran_is_open():
        reader._close_wfsx()


class WFSXSource:
    """Context-owned metadata and one-record workspace, never an eager cache."""

    def __init__(self, path: Path, metadata: WFSXMetadata):
        import sisl

        self.metadata = metadata
        self.path = path
        self._closed = False
        self._iterator = None
        self._reader = None
        try:
            self._reader = sisl.get_sile(
                str(path), lattice=sisl.Lattice(metadata.cell_angstrom)
            )
            self.nspin, no_u, self.nk, self.gamma_only = self._reader.read_sizes()
            if self.nspin != metadata.nspin:
                raise UnsupportedSpinMode(
                    f"nspin: WFSX={self.nspin}, metadata={metadata.nspin}; correct the input"
                )
            if no_u != metadata.no_u:
                raise InconsistentMetadata(
                    f"basis: WFSX no_u={no_u}, metadata={metadata.no_u}; supply exact AO order"
                )
            self.kpoints, self.source_weights, counts = self._reader.read_info()
            self.kpoints = np.asarray(self.kpoints, dtype=float)
            self.source_weights = np.asarray(self.source_weights, dtype=float)
            self.channels = (0, 1) if self.nspin == 2 else (0,)
            if (
                self.nk <= 0
                or self.kpoints.shape != (self.nk, 3)
                or self.source_weights.shape != (self.nk,)
                or np.asarray(counts).shape != (len(self.channels), self.nk)
                or not np.all(np.asarray(counts) == metadata.nbasis)
            ):
                raise IncompleteSpectrum(
                    f"header: require {metadata.nbasis} states at every k/spin; remove band/energy filters"
                )
            if not np.all(np.isfinite(self.kpoints)) or not np.all(
                np.isfinite(self.source_weights)
            ):
                raise InconsistentMetadata(
                    "header k/weights: non-finite values; re-export valid data"
                )
            if np.any(self.source_weights <= 0):
                raise InvalidKWeights("header: source weights must be positive")
            if metadata.weight_semantics == "selected-list" and not np.allclose(
                self.source_weights, 1.0, atol=1e-8, rtol=0
            ):
                raise InvalidKWeights("selected-list: require raw unit source weights")
            if metadata.weight_semantics == "scf-folded" and not np.isclose(
                self.source_weights.sum(), 1.0, atol=1e-8, rtol=0
            ):
                raise InvalidKWeights("scf-folded: original weights must sum to one")
            basis = self._reader.read_basis()
            names = tuple(
                tuple(str(orb.name()) for orb in atom.orbitals) for atom in basis
            )
            symbols = tuple(str(atom.symbol) for atom in basis)
            if (
                names != metadata.orbital_names_by_atom
                or symbols != metadata.atom_symbols
            ):
                raise InconsistentMetadata(
                    "basis: WFSX atom/AO order differs; supply the exact ordered map"
                )
            row_positions = np.repeat(
                metadata.positions_angstrom,
                [len(atom) for atom in metadata.orbital_names_by_atom],
                axis=0,
            )
            if self.nspin in (4, 8):
                row_positions = np.repeat(row_positions, 2, axis=0)
            self._row_positions = np.linalg.solve(
                metadata.cell_angstrom.T, row_positions.T
            ).T
            self.kpoints.flags.writeable = False
            self.source_weights.flags.writeable = False
        except WFSXError:
            raise
        except Exception as error:
            raise IncompleteSpectrum(
                f"file {path}: native header/basis parse failed; "
                "re-export a complete valid WFSX file and correct its metadata"
            ) from error
        finally:
            if self._reader is not None:
                _close_reader(self._reader)

    def close(self) -> None:
        """Close the source and its active generator, including early exits."""
        if not self._closed:
            try:
                if self._iterator is not None:
                    self._iterator.close()
            finally:
                self._iterator = None
                _close_reader(self._reader)
                self._closed = True

    def iter_eigenstates(self):
        """Yield complete records in original file order; retain blocks explicitly."""
        if self._closed:
            raise InconsistentMetadata("source is closed; open a new source context")
        if (
            self._iterator is not None
            and getgeneratorstate(self._iterator) == GEN_CLOSED
        ):
            self._iterator = None
        if self._iterator is not None:
            raise InconsistentMetadata(
                "source already has an active iterator; close it before restarting"
            )
        self._iterator = self._iterate()
        return self._iterator

    def _iterate(self):
        raw = self._reader.yield_eigenstate()
        count = 0
        try:
            for ordinal, state in enumerate(raw):
                ik, channel_index = divmod(ordinal, len(self.channels))
                spin = int(state.info.get("spin", 0))
                kpoint = np.array(state.info["k"], dtype=float, copy=True)
                delta = (kpoint - self.kpoints[ik] + 0.5) % 1.0 - 0.5
                if spin != self.channels[channel_index] or not np.all(
                    np.abs(delta) <= 1e-8
                ):
                    raise InconsistentMetadata(
                        f"record {ordinal}: k/spin differs from WFSX header; re-export consistent records"
                    )
                source_weight = float(state.info["weight"])
                if (
                    not np.isfinite(source_weight)
                    or source_weight <= 0
                    or not np.isclose(
                        source_weight, self.source_weights[ik], atol=1e-8, rtol=0
                    )
                ):
                    raise InvalidKWeights(
                        f"file {self.path}: record {ordinal} k={kpoint.tolist()} spin={spin} "
                        f"weight={source_weight}: correct finite positive per-channel weights "
                        "to match the original per-k export weight and re-export"
                    )
                if state.info.get("gauge") != self.metadata.gauge:
                    raise UnknownGauge(
                        f"record {ordinal}: require SIESTA orbital gauge"
                    )
                energies = np.array(state.eig, dtype=float, copy=True)
                original_ids = np.array(state.info["index"], copy=True)
                expected_ids = np.arange(self.metadata.nbasis)
                for field, values in (
                    ("eigenvalues", energies),
                    ("coefficients", state.state),
                ):
                    if not np.all(np.isfinite(values)):
                        raise IncompleteSpectrum(
                            f"record {ordinal} k={kpoint.tolist()} spin={spin}: "
                            f"non-finite {field}; re-export the complete finite spectrum"
                        )
                if (
                    energies.shape != (self.metadata.nbasis,)
                    or np.asarray(state.state).shape
                    != (self.metadata.nbasis, self.metadata.nbasis)
                    or original_ids.shape != expected_ids.shape
                    or not np.issubdtype(original_ids.dtype, np.integer)
                    or not np.array_equal(np.sort(original_ids), expected_ids)
                ):
                    raise IncompleteSpectrum(
                        f"record {ordinal} k={kpoint.tolist()} spin={spin}: "
                        f"require all finite {self.metadata.nbasis} state IDs 0..{self.metadata.nbasis - 1}; "
                        "remove filters and re-export the complete spectrum"
                    )
                coefficient_dtype = str(np.asarray(state.state).dtype)
                energy_dtype = str(np.asarray(state.eig).dtype)
                coefficients = np.array(
                    state.state.T, dtype=np.complex128, order="F", copy=True
                )
                order = np.argsort(original_ids)
                if not np.array_equal(original_ids, expected_ids):
                    coefficients = coefficients[:, order]
                    energies = energies[order]
                # MathDoc: tb2j/siesta-wfsx-spectral#energy_reference
                energies -= self.metadata.fermi_energy_ev
                # MathDoc: tb2j/siesta-wfsx-spectral#orbital_lattice_gauge
                # sisl has already converted Cartesian 1/Bohr k to fractional.
                coefficients *= np.exp(2j * np.pi * (self._row_positions @ kpoint))[
                    :, None
                ]
                for array in (
                    kpoint,
                    expected_ids,
                    original_ids,
                    energies,
                    coefficients,
                ):
                    array.flags.writeable = False
                count += 1
                yield WFSXBlock(
                    ordinal,
                    ik,
                    spin,
                    kpoint,
                    source_weight,
                    expected_ids,
                    original_ids,
                    energies,
                    coefficients,
                    coefficient_dtype,
                    energy_dtype,
                )
            if count != self.nk * len(self.channels):
                raise IncompleteSpectrum(
                    f"records: expected {self.nk * len(self.channels)}, read {count}"
                )
        except WFSXError:
            raise
        except Exception as error:
            expected_k = self.kpoints[
                min(count // len(self.channels), self.nk - 1)
            ].tolist()
            expected_spin = self.channels[count % len(self.channels)]
            raise IncompleteSpectrum(
                f"file {self.path}: record {count} k={expected_k} spin={expected_spin}: "
                "native record parse failed; correct stored k/spin/state records "
                "and re-export the complete valid spectrum"
            ) from error
        finally:
            try:
                raw.close()
            finally:
                _close_reader(self._reader)
                self._iterator = None
