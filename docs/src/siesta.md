# SIESTA Interface Documentation

The SIESTA interface in HamiltonIO provides comprehensive tools for reading and analyzing electronic structure data from SIESTA DFT calculations using the sisl library as backend.

## Overview

The SIESTA interface handles:
- **SIESTA output files** (`.fdf`, `.nc`, `.HSX`, `.WFSX`)
- **Spin configurations** (non-polarized, collinear, non-collinear, spin-orbit)
- **Real-space Hamiltonians** and overlap matrices
- **Electronic structure analysis** with k-space transformations

## Core Components

### SiestaHamiltonian Class

The main class for handling SIESTA Hamiltonian data, extending `LCAOHamiltonian`.

```python
from HamiltonIO.siesta import SiestaHam

# Read from SIESTA calculation
model = SiestaHam("siesta.fdf", spin=0)  # spin-up channel

# Basic properties
print(f"Number of basis functions: {model.nbasis}")
print(f"Number of R vectors: {len(model.Rlist)}")
print(f"Spin configuration: {model.nspin}")

# Get Hamiltonian and overlap matrices
H_k = model.get_Hk([0, 0, 0])  # k-space Hamiltonian
S_k = model.get_Sk([0, 0, 0])  # k-space overlap matrix

# Solve eigenvalue problem
H, S, evals, evecs = model.HSE_k([0, 0, 0])
```

### SislParser Class

Low-level parser using sisl backend for flexible data extraction.

```python
from HamiltonIO.siesta import SislParser

# Initialize parser
parser = SislParser(
    fdf_fname="siesta.fdf",
    ispin=0,  # spin channel (0=up, 1=down, None=both)
    read_H_soc=True,  # read spin-orbit coupling
    orth=False  # don't orthogonalize
)

# Get model
model = parser.get_model()
```

## Spin Configurations

### Non-Polarized Systems
```python
# Single spin channel
model = SiestaHam("siesta.fdf")
print(f"Spin type: non-polarized")
print(f"Basis functions: {model.nbasis}")
```

### Collinear Spin-Polarized
```python
# Separate spin channels
model_up = SiestaHam("siesta.fdf", spin=0)    # spin-up
model_down = SiestaHam("siesta.fdf", spin=1)  # spin-down

# Or get both channels
parser = SislParser("siesta.fdf", ispin=None)
model_up, model_down = parser.get_model()
```

### Non-Collinear/Spin-Orbit
```python
# Spinor representation
model = SiestaHam("siesta.fdf", read_H_soc=True)
print(f"Basis functions (spinor): {model.nbasis}")  # 2 × orbitals

# Access SOC components
if hasattr(model, 'HR_soc'):
    print("SOC Hamiltonian available")
    print(f"Max SOC strength: {model.get_max_Hsoc_abs()}")
```

Ordinary `SislParser(..., read_H_soc=False).get_model()` accepts both
four-component noncollinear and eight-component spin-orbit Hamiltonian storage.
Both use interleaved AO spinors (`orbital1_up`, `orbital1_down`, …).
The noncollinear converter excludes the overlap slot from the Hamiltonian;
the separate overlap matrix is retained. SOC decomposition still requires
independently available SOC operators, not just a full noncollinear Hamiltonian.

## File Format Support

### Input Files
- **`.fdf`**: Main SIESTA input file
- **`.nc`**: NetCDF output with Hamiltonian data
- **`.HSX`**: Hamiltonian and overlap matrices
- **`.WFSX`**: Complete wavefunctions; use the context-managed `SiestaWFSXParser` stream and explicit coordinate/spin map below.

### Reading Examples
```python
# From FDF file (recommended)
model = SiestaHam("calculation.fdf", spin=0)

# Direct NetCDF access
from HamiltonIO.siesta.mysiesta_nc import MySiestaNC
nc = MySiestaNC("siesta.nc")
qtot = nc.read_qtot()  # total charge
H_soc = nc.read_soc_hamiltonian()  # SOC Hamiltonian
```

## Advanced Features

### Spin-Orbit Coupling Analysis

```python
# Read with SOC splitting
parser = SislParser("siesta.fdf", read_H_soc=True)
model = parser.get_model()

# Access SOC and non-SOC parts
if model.split_soc:
    print("SOC Hamiltonian split available")
    
    # Rotate SOC quantization axis
    model.set_Hsoc_rotation_angle([np.pi/4, np.pi/6])  # theta, phi
    
    # Adjust SOC strength
    model.set_so_strength(0.5)  # 50% SOC strength
```

### Orbital Analysis

```python
# Get orbital information
orbs = model.orbs
print("Orbital labels:")
for i, orb in enumerate(orbs):
    print(f"  {i}: {orb}")

# Orbital dictionary by atom
parser = SislParser("siesta.fdf")
parser.get_model()
print("Orbitals by atom:")
for atom_idx, orb_list in parser.orb_dict.items():
    print(f"  Atom {atom_idx}: {orb_list}")
```

### k-Space Calculations

```python
# Single k-point
k_point = [0.25, 0.25, 0.0]
H, S, evals, evecs = model.HSE_k(k_point)

# Multiple k-points
from ase.dft.kpoints import monkhorst_pack
kpts = monkhorst_pack([4, 4, 4])

H_all, S_all, evals_all, evecs_all = model.HS_and_eigen(kpts)
print(f"Eigenvalues shape: {evals_all.shape}")  # (nk, nbasis)
```

### Real-Space Analysis

```python
# Get all R-space matrices
HR_all = model.get_all_HR()  # All R vectors
SR_all = model.get_SR_all()  # Overlap matrices

# Specific R vector
R_vector = (1, 0, 0)
HR_specific = model.get_HR(R=R_vector)
```

## Data Structures

### SiestaHamiltonian Properties
```python
# Dimensions
model.nbasis      # Number of basis functions
model.norb        # Number of orbitals
model.nspin       # Number of spin channels
model.nel         # Number of electrons

# Spatial data
model.atoms       # ASE Atoms object
model.Rlist       # R-vector list
model.positions   # Atomic positions
model.cell        # Unit cell

# Electronic structure
model.orbs        # Orbital labels
model.efermi      # Fermi energy (if available)
```

### Spin-Orbit Properties
```python
# SOC-specific attributes (when read_H_soc=True)
model.HR_soc      # SOC part of Hamiltonian
model.HR_nosoc    # Non-SOC part
model.split_soc   # Boolean flag
model.soc_rotation_angle  # [theta, phi] for quantization axis
model.so_strength # SOC strength factor
```

## Usage Examples

### Basic Electronic Structure

```python
from HamiltonIO.siesta import SiestaHam
import numpy as np

# 1. Load SIESTA calculation
model = SiestaHam("siesta.fdf", spin=0)

# 2. Calculate band structure along high-symmetry path
k_path = np.array([
    [0.0, 0.0, 0.0],  # Gamma
    [0.5, 0.0, 0.0],  # X
    [0.5, 0.5, 0.0],  # M
    [0.0, 0.0, 0.0]   # Gamma
])

bands = []
for k in k_path:
    evals, evecs = model.solve(k)
    bands.append(evals)

bands = np.array(bands)
print(f"Band structure shape: {bands.shape}")
```

### Spin-Polarized Analysis

```python
# Compare spin channels
model_up = SiestaHam("siesta.fdf", spin=0)
model_down = SiestaHam("siesta.fdf", spin=1)

# Density of states at Gamma point
evals_up, _ = model_up.solve([0, 0, 0])
evals_down, _ = model_down.solve([0, 0, 0])

print("Spin splitting at Gamma:")
for i in range(min(len(evals_up), len(evals_down))):
    splitting = evals_up[i] - evals_down[i]
    print(f"  Band {i}: {splitting:.3f} eV")
```

### Spin-Orbit Coupling Analysis

```python
# Load with SOC
model = SiestaHam("siesta.fdf", read_H_soc=True)

# Analyze SOC strength
if model.split_soc:
    soc_strength = model.get_max_Hsoc_abs()
    print(f"Maximum SOC matrix element: {soc_strength:.3f} eV")
    
    # Compare with/without SOC
    model.set_so_strength(0.0)  # Turn off SOC
    evals_nosoc, _ = model.solve([0, 0, 0])
    
    model.set_so_strength(1.0)  # Full SOC
    evals_soc, _ = model.solve([0, 0, 0])
    
    print("SOC effect on eigenvalues:")
    for i in range(min(len(evals_nosoc), len(evals_soc))):
        shift = evals_soc[i] - evals_nosoc[i]
        print(f"  Level {i}: {shift:.3f} eV")
```

### Complete streamed WFSX states

For a Hamiltonian-independent import, use `HamiltonIO.siesta.wfsx.SiestaWFSXParser`. This API requires explicit flat metadata supplied by the consumer; it does not read `.fdf`, `.HSX`, `.nc`, Hamiltonian or overlap files, and does not diagonalize a Hamiltonian.

```python
from HamiltonIO.siesta.wfsx import SiestaWFSXParser

# Obtain every value below from the calculation/export that produced WFSX.
metadata = {
    "schema_version": 1,                    # required supported integer version
    "cell_angstrom": cell,                   # (3, 3), lattice vectors in Å
    "positions_angstrom": positions,         # (natom, 3), in Å
    "atom_symbols": symbols,                 # ordered by atom
    "orbital_names_by_atom": ao_names,       # exact ordered AO labels by atom
    "nspin": nspin,                          # 1, 2, 4, or 8
    "fermi_energy_ev": fermi_energy,         # explicit absolute Ef, in eV
    "fermi_source": "SIESTA output ...",     # provenance
    "electron_count": electron_count,
    "electron_source": "SIESTA output ...",  # provenance
    "occupation_convention": "Fermi-Dirac",
    "electronic_temperature_k": temperature,
    "source_provenance": "calculation/export identifier",
    "weight_semantics": "selected-list",     # or "scf-folded"
    "eigenvalue_reference": "absolute-eV",
    "gauge": "orbital",
    "spinor_layout": None if nspin in (1, 2) else "interleaved",
    # "scalar_symmetry": {},                 # optional explicit declarations
}

parser = SiestaWFSXParser("siesta.WFSX", metadata)
with parser.open() as source:
    for block in source.iter_eigenstates():
        print(block.spin, block.kpoint, block.eigenvalues.shape,
              block.coefficients.shape)
```

The required metadata records the lattice and positions, ordered atom/AO mapping, spin mode, absolute Fermi energy and its provenance, electron count and its provenance, Fermi-Dirac occupation convention and temperature, source provenance, k-weight semantics, and the supported raw SIESTA orbital gauge. Eigenvalues must be declared as `absolute-eV`; the reader subtracts the supplied `fermi_energy_ev` exactly once. `weight_semantics` is either `selected-list` (unit source weights) or `scf-folded` (original weights summing to one). Scalar modes use `spinor_layout=None`; `nspin=4` and `nspin=8` require `spinor_layout="interleaved"`. Optional `scalar_symmetry` is a mapping of string declarations to booleans. The metadata must describe the same ordered basis and complete spectrum as the WFSX file.

The metadata mapping requires `schema_version=1`; missing or unsupported versions fail before file access. Every raw spin record must also carry a finite, positive weight matching its checked k-point header weight. This prevents a later collinear channel from hiding an invalid earlier weight.

Each yielded `WFSXBlock` is one complete `(k-point, spin)` record in original file order. Its `coefficients` has AO-by-state shape `(nbasis, nbasis)` and working dtype `complex128`; `eigenvalues` has shape `(nbasis,)` and is shifted to eV relative to Ef. `coefficient_dtype` and `energy_dtype` preserve the source array dtype names, so the working cast does not imply greater source precision. The block also provides `original_index`, `kpoint_index`, `spin`, fractional `kpoint`, `source_weight`, ordered `state_ids` and `original_state_ids`.

For `nspin=2`, spin channels 0 and 1 are separate records. For `nspin=4` and `nspin=8`, each record is a full spinor basis with interleaved up/down AO slots and `nbasis=2*no_u`; these are not scalar channels. Coefficients use the SIESTA lattice gauge and retain the source's nonorthogonal S-normalization. The reader does not Euclidean-renormalize the columns or construct/return an overlap matrix. A caller retaining blocks across iterator steps must stage them explicitly; the reader keeps only header metadata and one record workspace.

The `with parser.open()` context owns the source and closes it on exhaustion, early exit, or an iteration error. A canceled iterator that has not yielded can be replaced within the same open context. Metadata is validated before the WFSX file is opened. Missing metadata/provenance raises `MissingMetadata`; inconsistent declarations or records raise `InconsistentMetadata`. This stream also reports `IncompleteSpectrum`, `InvalidKWeights`, `UnsupportedSpinMode`, and `UnknownGauge`. Native header/record parsing failures become `IncompleteSpectrum` with the original exception chained and owned handles closed. HamiltonIO defines additional owned error categories for coordinate mapping and downstream spectral preparation; this stream alone does not perform symmetry reduction or operator modifications.

The explicit-metadata context-managed stream and map replace the old eager WFSX reader and broken Hamiltonian-loading wrapper. No compatibility aliases or automatic H/S fallback are provided.

The WFSX fixture tests use the pinned TB2J fixture source at commit `743598c`; set `TB2J_WFSX_FIXTURES` to that checkout's `tests/siesta_wfsx_fixtures` directory rather than copying or maintaining divergent fixtures. From the HamiltonIO checkout, the documented invocation is:

```bash
rtk env PYTHONPATH=. TB2J_WFSX_FIXTURES=/path/to/TB2J/tests/siesta_wfsx_fixtures \
  /home/hexu/projects/myenvs/mydev/bin/python -m pytest tests/test_wfsx.py
```

The numerical energy and gauge conventions are governed by MathDoc `tb2j/siesta-wfsx-spectral` in the shared TB2J Project's `mathdocs/` authority. This API description does not duplicate its derivations or imply downstream exchange, Green-function, or performance results.

### Coordinate and spin lookup

Pass an explicit requested mesh to `open`. Coordinates are fractional and matched modulo reciprocal integers, with componentwise absolute tolerance `1e-8` and zero relative tolerance. Requested weights must be explicit, positive and uniform; their sum must separately equal one within absolute `1e-8` and zero relative tolerance. A selected subset defines its own quadrature. File order and requested order need not agree.

```python
mesh = {"kpoints": requested_fractional_kpoints, "weights": requested_weights}
# Required only for SCF-folded source weights; this is the ORIGINAL full SCF
# domain, not a requested subset or a list of folded representatives.
metadata["scf_mesh"] = {
    "kpoints": original_full_scf_kpoints,
    "weights": original_full_scf_weights,
}
metadata["scalar_symmetry"] = {
    "real_hamiltonian": True,
    "no_soc": True,
    "no_orbital_field": True,
    "no_spin_spiral": True,
}
parser = SiestaWFSXParser("siesta.WFSX", metadata)
with parser.open(mesh, reduce_scalar=True) as source:
    mapping = source.map
    # Shapes: (nrequested, nchannels); original file record ordinals, and
    # whether conjugating that scalar coefficient record gives the request.
    print(mapping.record_indices, mapping.inverted)
    for block in source.iter_eigenstates():
        if block.representative_index is None:
            continue  # Extra export outside this requested domain.
        canonical_c = block.coefficients.conj() if block.conjugated else block.coefficients
        # Stage only block.stage records. Other records for the representative
        # must validate its operators before a downstream consumer uses folding.
```

`reduce_scalar=False` is the default. Missing exported scalar partners can still be reconstructed when all four symmetry declarations are true. `reduce_scalar=True` additionally groups explicitly exported inverse partners only when the entire requested domain is inversion-closed and every inverse match is unique and mutual. Optional internal grouping is disabled for a non-closed domain, including one with some paired points; no missing point is added and no requested weight changes. Gamma and other self-inverse coordinates are counted once. Collinear channels remain independent. Spinors (`nspin=4` or `8`) require direct full-grid lookup; requesting scalar reduction raises `UnsupportedSpinMode`, and a missing spinor point raises `MissingKPoint`.

`scf-folded` validates every original export weight against the original full SCF domain before any subset selection or internal grouping. An explicit or self-inverse record serves one original slot; an inversion representative serves two. A `selected-list` export instead requires raw unit weights and uses only the consumer's explicit integration weights. Neither path renormalizes a selected subset of SCF weights.

The frozen map exposes `mesh`, `record_indices`, `inverted`, `representative_indices`, `representative_inverted`, `representative_kpoints`, `stage_record_indices`, `record_representatives`, `record_conjugated`, `requires_operator_validation`, and `symmetry_provenance`. Representative indices select canonical requested coordinates; `representative_inverted` transforms their scalar states to each requested slot. Stage records are the earliest original records for each representative/channel, so they precede any partner validation records. Blocks retain their original coordinate and coefficients; their `conjugated` flag transforms to the representative coordinate. This is an O(nk) staging plan, not an all-k coefficient cache.

`symmetry_provenance="declaration-only"` identifies reconstruction without an exported partner. When both partners are supplied and internally grouped, `requires_operator_validation=True` and provenance reports `exported-partners-require-operator-validation`. A downstream spectral consumer must check their normalization/generalized eigenpairs or recovered operators before using this grouping. Coordinate matching alone cannot certify operator symmetry. No same-complex-energy Green conjugation or twice-real shortcut is implied.

Duplicate/ambiguous requested or exported coordinates raise `AmbiguousKPoint`. Missing coordinates raise `MissingKPoint`; absent symmetry or original SCF declarations raise `MissingMetadata`; invalid integration weights raise `InvalidKWeights`. All arrays in the mesh and map are read-only.


## Integration with HamiltonIO

### Convert to Standard Format

```python
# Convert to LCAOHamiltonian
from HamiltonIO.lcao_hamiltonian import LCAOHamiltonian

# Extract SIESTA data
HR = model.get_all_HR()
SR = model.get_SR_all() 
Rlist = model.Rlist

# Create LCAO model
lcao_model = LCAOHamiltonian(
    HR=HR,
    SR=SR,
    Rlist=Rlist,
    nbasis=model.nbasis,
    atoms=model.atoms,
    nspin=model.nspin
)
```

### Fermi Level Analysis

```python
# Calculate Fermi energy
from ase.dft.kpoints import monkhorst_pack

kpts = monkhorst_pack([8, 8, 8])
evals, _ = model.solve_all(kpts)

# Get Fermi level (if nel is available)
if hasattr(model, 'nel') and model.nel is not None:
    efermi = model.get_fermi_energy(evals, kweights=None)
    print(f"Fermi energy: {efermi:.3f} eV")
```

## Performance Notes

- **sisl backend**: Leverages optimized sisl library for file I/O
- **Memory management**: Large systems benefit from sparse matrix storage
- **k-point parallelization**: Use `solve_all()` for efficient multiple k-points
- **SOC calculations**: Spinor representation doubles memory requirements

## Common Issues

- **File paths**: Ensure `.nc` file is in same directory as `.fdf`
- **Spin indexing**: `spin=0` (up), `spin=1` (down), `spin=None` (both)
- **SOC compatibility**: Requires SIESTA compiled with SOC support
- **Basis ordering**: Orbital labels follow SIESTA conventions
- **Units**: Energies in eV, positions in Bohr (converted automatically)
- **Memory**: Large systems may require chunked k-point calculations