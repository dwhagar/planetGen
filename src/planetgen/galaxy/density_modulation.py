# planetgen/galaxy/density_modulation.py

"""
The superbubbles' factor on the young stars' density (GEN.393; docs/design/galaxy/superbubble-density.md sections 3 and 8)
=========================================================================================================================

A density read of a shape that carries a bubble handle (`GalaxyShape.bubbles`, `galaxy.bubble_field.BubbleField`) multiplies
the young population by the bubbles' factor at the point; the intermediate and old populations, the bulge, the halo and the
components are not changed (Boss, 2026-10-16). `galaxy.density` calls this module once in each form of the term sum
(`relative_density`, `population_densities`, `population_densities_array`, `total_density_array`) and the factor never enters the
term sums themselves, so the term sums stay what the model is and a shape with no handle reads exactly as before.

The total changes by what the young stars change by: `(factor - 1)` times the young density with no bubble in it, which each
form reads from the bubble-free shape (`density.bubble_free`), so the factor is never applied twice and never feeds the
bubbles' own placement.
"""

import numpy as np


def young_factor(shape, position_pc):
    """The bubbles' factor on the young stars at `position_pc`: 1 for a shape with no bubble handle."""
    return 1.0 if shape.bubbles is None else shape.bubbles.young_factor(shape, position_pc)


def young_factor_array(shape, x, y, z):
    """`young_factor` at arrays of points (one, or an array that broadcasts against them)."""
    if shape.bubbles is None:
        return np.ones(np.broadcast(np.asarray(x), np.asarray(y), np.asarray(z)).shape)
    return shape.bubbles.young_factor_array(shape, x, y, z)


def cell_young_scale(shape, center_pc, edge_pc):
    """
    What turns the young density read at a cell's center into the cell's mean (GEN.395): the factor's mean over the cell over its value at the
    center, 1 for a shape with no handle and for a cell no bubble reaches (a read there is exactly what it was).
    """
    if shape.bubbles is None:
        return 1.0
    mean = shape.bubbles.cell_mean_young_factor(shape, center_pc, edge_pc)
    if mean == 1.0:
        return 1.0
    here = shape.bubbles.young_factor(shape, center_pc)
    return mean / here if here > 0.0 else 1.0
