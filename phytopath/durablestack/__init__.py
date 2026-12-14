"""Module 6: Pathogen-Informed Haplotype Stacking, Durability Simulation & Markers."""
from .stack_optimizer import optimize_durable_stack
from .breakdown_sim import simulate_resistance_durability
from .marker_designer import design_diagnostic_markers

__all__ = [
    "optimize_durable_stack",
    "simulate_resistance_durability",
    "design_diagnostic_markers",
]
