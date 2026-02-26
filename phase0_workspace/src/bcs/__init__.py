"""Core BCS lattice model package for Phase 0."""

from .model import (
    SiteSystem,
    anticommutator,
    commutator,
    is_hermitian,
    noninteracting_many_body_energies,
    noninteracting_single_particle_energies,
)
from .bdg import (
    build_bdg_matrix,
    build_normal_matrix,
    build_pairing_matrix,
    ground_state_energy as bdg_ground_state_energy,
    many_body_energies as bdg_many_body_energies,
    quasiparticle_energies,
)
from .scalable import (
    build_sparse_hamiltonian,
    ground_state_energy_sparse,
    sector_dimension,
    sector_states,
)

__all__ = [
    "SiteSystem",
    "commutator",
    "anticommutator",
    "is_hermitian",
    "noninteracting_single_particle_energies",
    "noninteracting_many_body_energies",
    "build_normal_matrix",
    "build_pairing_matrix",
    "build_bdg_matrix",
    "quasiparticle_energies",
    "bdg_ground_state_energy",
    "bdg_many_body_energies",
    "sector_states",
    "sector_dimension",
    "build_sparse_hamiltonian",
    "ground_state_energy_sparse",
]
