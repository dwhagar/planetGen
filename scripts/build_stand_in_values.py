#!/usr/bin/env python3
"""
Builds the list of every stand-in value (GEN.725) from the stand-in registry of the gap-filling plan.

    python scripts/build_stand_in_values.py            # write docs/design/research/stand-in-values.md
    python scripts/build_stand_in_values.py --check    # build in memory and fail if the committed file differs

The registry is the markdown tables of `docs/design/research/gap-filling-plan.md`: the ranked fills of section 5 (5.1 to 5.3), the
generated dial ranges of 6.3a, the fills of the shared download step in 6.6 and the stand-ins of the atmosphere mixture draw in 6.7 and those of the young-group draw in 6.8.
Every one of those tables carries a Tier column (Boss's nine source tiers, T1 to T9) and a Tweak column (L0 to L4). The list is
copied from them and never typed by hand, so it cannot drift; `src/tests/test_stand_in_values.py` fails when it does or when a row
lacks a tier or a tweak.
"""

import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PLAN = os.path.join(HERE, "..", "docs", "design", "research", "gap-filling-plan.md")
OUT = os.path.join(HERE, "..", "docs", "design", "research", "stand-in-values.md")
WIRING = os.path.join(HERE, "..", "docs", "design", "research", "wiring-register.md")
BURN_DOWN = os.path.join(HERE, "..", "docs", "design", "research", "burn-down-register.md")
EVIDENCE = os.path.join(HERE, "..", "docs", "design", "research", "evidence-register.md")

TIERS = (
    ("T1", "Verified", "read in the source and the value is the source's"),
    ("T2", "Confident unverified", "from a source we trust but have not opened or cannot check"),
    ("T3", "Marginal unverified", "from a source we doubt, or a bracket from sources that disagree"),
    ("T4", "Unverified", "no source at all for the value, only a reason for its range"),
    ("T5", "Confident educated guess based on physics", "a law of physics fixes the form and the size to within a factor of a few"),
    ("T6", "Marginal educated guess based on physics", "physics fixes the form, but the size is argued, not derived"),
    ("T7", "Educated guess based on inferred physics", "the physics is itself inferred from other bodies or other regimes"),
    ("T8", "Educated guess based on reputable fringe or new physics", "a published but not yet accepted mechanism"),
    ("T9", "Educated guess based on needed output (full tweak)", "chosen so that the generated sky matches what has to come out"),
)
TWEAKS = (
    ("L0", "As envisioned", "the value is used as its source gives it"),
    ("L1", "Nudged inside the source's uncertainty", "moved within the error bar the source prints"),
    ("L2", "Tuned to a published statistic", "moved until a published count or distribution is reproduced (a tuning target)"),
    ("L3", "Hand-tuned against a sweep", "chosen by running the generator over many draws and looking at the outcome"),
    ("L4", "Fitted to the outcome with no independent source", "the number is whatever makes the output right"),
)

STATUSES = (
    ("observed in a planet", "the thing itself has been measured in a planet, moon, star or other body (a solar-system body counts)"),
    ("observed in a lab", "made or measured in a laboratory, shock or diamond-cell experiment, but not found in a body"),
    ("predicted only", "theory, a model or a recalled value stands for it: nobody has seen the thing, or the row has not recorded that someone has"),
    ("disputed", "a detection or a measurement is claimed and doubted, or the sources disagree about whether it exists"),
)
"""tuple: The evidence status of a row (GEN.1428; Boss, 2026-11-08): whether the thing the row stands for has been seen, which is a different question from how good its source is (the tier)."""

DEFAULT_STATUS = "predicted only"
"""str: The status of a row `evidence-register.md` does not name: observed in a planet or lab only where the source says so."""

TIER_CODE = re.compile(r"T[1-9]\b")
TWEAK_CODE = re.compile(r"L[0-4]\b")

SECTIONS = (
    ("5.1", "5.1 Galaxy laws", ("Id", "Kind", "Tier", "Tweak", "Fill (ranked)", "Wrong if", "Result lands as")),
    ("5.2", "5.2 Body composition", ("Id", "Kind", "Tier", "Tweak", "Fill (ranked)", "Wrong if", "Result lands as")),
    ("5.3", "5.3 Atmosphere", ("Id", "Kind", "Tier", "Tweak", "Fill (ranked)", "Wrong if", "Result lands as")),
    ("6.3a", "6.3a Ranges of the galaxy shape dials", ("Lever", "Range", "Label", "Tier", "Tweak", "Source")),
    ("6.6", "6.6 Fills of the shared download step", ("fill_id", "kind", "tier", "tweak", "stand-in", "replaced_by", "sources")),
    ("6.7", "6.7 Stand-ins of the atmosphere mixture draw",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.8", "6.8 Stand-ins of the hours outside in a day",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.9", "6.9 Stand-ins of how a rendered body is drawn",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.10", "6.10 Stand-ins of the radius valley",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.11", "6.11 Stand-ins of the young-group draw",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.12", "6.12 Stand-ins of the orbit elements",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.13", "6.13 Stand-ins of the tidal heating",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.14", "6.14 Stand-ins of the spin and its despinning",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.15", "6.15 Stand-ins of the trapped radiation belts",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.16", "6.16 Stand-ins of the interior heat and the r-process uranium",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.18", "6.18 Stand-ins of the life constants",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.19", "6.19 Stand-ins of the life class rules",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.20", "6.20 Stand-ins of the planet mass law",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.21", "6.21 Stand-ins of the life timeline and the biogenic oxygen",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.22", "6.22 Stand-ins of the class cut-over",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.23", "6.23 Stand-ins of the tidal rheology",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.24", "6.24 Stand-ins of the spin torques",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.25", "6.25 Stand-ins of the moon orbits",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.26", "6.26 Stand-ins of the birth spin from the last impacts",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.30", "6.30 Stand-ins of the dynamo field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.142", "6.142 Stand-ins of the dynamo wiring",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.143", "6.143 Stand-ins of the belt dose a moon takes",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.144", "6.144 Stand-ins of the induced field of cores and planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.31", "6.31 Stand-ins of the accreting compact binaries",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.32", "6.32 Stand-ins of the neutron star structure",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.33", "6.33 Stand-ins of the stellar spectra",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.34", "6.34 Stand-ins of the alpha-enhanced tracks and the age-metallicity relation",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.35", "6.35 Stand-ins of the condensates by temperature",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.36", "6.36 Stand-ins of the planet architecture",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.37", "6.37 Stand-ins of the brown dwarf ceiling",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.38", "6.38 Stand-ins of the aluminium-26 and iron-60 at birth",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.39", "6.39 Stand-ins of the X-ray saturation time by mass",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.40", "6.40 Stand-ins of the brackets the atmosphere recipes still draw by design",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.41", "6.41 Stand-ins of the derived taxon kernel",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.42", "6.42 Stand-ins of the brackets the research items GEN.480 and GEN.489 to GEN.493 leave",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.43", "6.43 Stand-ins of the mass left in a belt",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.44", "6.44 Stand-ins of the chondrite-group map",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.45", "6.45 Stand-ins of the rock types from bulk oxides",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.46", "6.46 Stand-ins of the comet ice budget",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.47", "6.47 Stand-ins of the cosmic-ray and particle doses and the ozone spread",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.48", "6.48 Stand-ins of the star counts' composition",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.49", "6.49 Stand-ins of the star class edges and the brown dwarf companion",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.50", "6.50 Stand-ins of the stellar mass function",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.51", "6.51 Stand-ins of the stars after the main sequence",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.52", "6.52 Stand-ins of the stellar [X/Fe] refit to Brewer and Fischer",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.53", "6.53 Stand-ins of the debris disks",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.60", "6.60 Stand-ins of the multiple-star limits and the white-dwarf planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.61", "6.61 Stand-ins of the potassium depletion by body class",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.62", "6.62 Stand-ins of the carbon dioxide far wing and the sulfuric acid cloud",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.63", "6.63 Stand-ins of the acid cloud's infrared optics and the minor-gas wings",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.80", "6.80 Stand-ins of the 3+1 quadruple stability network",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.81", "6.81 Stand-ins of the 2+2 quadruple stability network",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.82", "6.82 Stand-ins of the oddity rates confirmed against papers",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.64", "6.64 Stand-ins of the NH3 active-Sun factor",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.57", "6.57 Stand-ins of the magma-ocean redox model",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.58", "6.58 Stand-ins of the dry-body carbon",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.65", "6.65 Stand-ins of the arm contrast of each stellar population",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.66", "6.66 Stand-ins of the low-mass main sequence and the star/brown-dwarf boundary",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.67", "6.67 Stand-ins of the stellar wind and flares at a world",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.68", "6.68 Stand-ins of the open-ocean equilibrium tide",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.69", "6.69 Stand-ins of the surface liquids",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.70", "6.70 Stand-ins of the ring origin",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.71", "6.71 Stand-ins of the resonance rings of small bodies",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.72", "6.72 Stand-ins of the oddity table and the weirdness dial",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.73", "6.73 Stand-ins of the disintegrating rocky planet",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.74", "6.74 Stand-ins of atmosphere retention",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.75", "6.75 Stand-ins of the nightside collapse of a locked planet's air",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.86", "6.86 Stand-ins of the rogue planet top-up",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.87", "6.87 Stand-ins of the rogue planet ejection speed",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.89", "6.89 Stand-ins of the rogue planet drift",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.90", "6.90 Stand-ins of the Venus-type spin",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.91", "6.91 Stand-ins of the seasonal swing",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.92", "6.92 Stand-ins of the resonant chains",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.98", "6.98 Stand-ins of the band winds",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.76", "6.76 Stand-ins of the super-puff radius",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.77", "6.77 Stand-ins of the helium enrichment of a thinning envelope",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.78", "6.78 Stand-ins of the giant-impact tilt of an ice giant",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.93", "6.93 Stand-ins of the collisional mantle stripping",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.79", "6.79 Stand-ins of the Hycean box",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.83", "6.83 Stand-ins of the scatter step of an outer disk",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.103", "6.103 Stand-ins of the interstellar asteroid fields",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.101", "6.101 Stand-ins of the oddity rates, second batch",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.100", "6.100 Stand-ins of the captured asteroid moons",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.110", "6.110 Stand-ins of the masses of ejected bodies",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.112", "6.112 Stand-ins of the moons carried out with ejected planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.113", "6.113 Stand-ins of the planets a birth cluster strips",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.115", "6.115 Stand-ins of the composition of a belt member",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.118", "6.118 Stand-ins of the captured small bodies of a planet",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.119", "6.119 Stand-ins of the composition of captured bodies",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.120", "6.120 Stand-ins of the asteroid belt page",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.121", "6.121 Stand-ins of the Lagrange trojans",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.122", "6.122 Stand-ins of the albedo colour of the star",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.125", "6.125 Stand-ins of the whole bodies at Lagrange points",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.126", "6.126 Stand-ins of the roundness engine and the binding energy",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.134", "6.134 Stand-ins of the structure of a giant",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.135", "6.135 Stand-ins of a giant's internal heat",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "replaced_by", "evidence")),
    ("6.136", "6.136 Stand-ins of the core's thermal history",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.156", "6.156 Stand-ins of the two cuts of the body type",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.186", "6.186 Stand-ins of the massive moons of rocky planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.177", "6.177 Stand-ins of the composition of a supernova remnant",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.188", "6.188 Stand-ins of the dust of a galaxy from its own gas",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.176", "6.176 Stand-ins of the sky tier table",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.179", "6.179 Stand-ins of the composition of a nebula",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.178", "6.178 Stand-ins of the progenitor and ejecta of a planetary nebula",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.180", "6.180 Stand-ins of the drawing of the system sky",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.181", "6.181 Stand-ins of the look of a sky star, the star caps and the page's reach",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.175", "6.175 Stand-ins of the sky catalogue of a system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.174", "6.174 Stand-ins of the glow band of the unresolved stars",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.171", "6.171 Stand-ins of the photometry of the system sky",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.187", "6.187 Stand-ins of the gas of the Magellanic Clouds in the nebula field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.190", "6.190 Stand-ins of the capture windows of a system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.191", "6.191 Stand-ins of the irregular moons of a planet",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.170", "6.170 Stand-ins of the picture of a ring and of a glowing body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.165", "6.165 Stand-ins of the habitable bodies per system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.185", "6.185 Stand-ins of the orbits of the scatter populations of an outer disk",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.172", "6.172 Stand-ins of the zone the regular moons of a giant form in",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.184", "6.184 Stand-ins of the binary-stripped Wolf-Rayet channel",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.193", "6.193 Stand-ins of the anoxic world",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.194", "6.194 Stand-ins of the mass the planets take from the disks and belts they caught it from",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.198", "6.198 Stand-ins of the heavy oxygen worlds and the thin oxygen worlds",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.192", "6.192 Stand-in of how far apart random placement keeps two systems",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.195", "6.195 Stand-ins of the embryos the planets stir out of a system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.196", "6.196 Stand-ins of the melting curves and the sourced rheology constants of water ice and rock",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.199", "6.199 Stand-ins of the cloud albedo of a world with an ocean",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.200", "6.200 Stand-in of the fire limit of a living world's air",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.201", "6.201 Stand-ins of oxygen and carbon dioxide judged by pressure",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.202", "6.202 Stand-ins of the asteroid field a supernova remnant hosts",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.203", "6.203 Stand-in of the speed of a hand-made asteroid field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.204", "6.204 Stand-in of the steam limit of the air of a body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.205", "6.205 Stand-ins of the strong-acid anions of a sealed ocean",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.206", "6.206 Stand-ins of the envelope a rocky planet captures and keeps",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.207", "6.207 Stand-in of the bodies an asteroid field stores",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.220", "6.220 Stand-ins of the clouds, lithium and hydrides of a cool giant's or brown dwarf's air",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.221", "6.221 Stand-ins of the nitrogen, sulfur and noble gases of a giant's envelope",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.228", "6.228 Stand-ins of the vapor pressure over aqueous sulfuric acid and its condensation window",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.229", "6.229 Stand-ins of the sulfur-cloud chemistry set and its gates",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.235", "6.235 Stand-ins of the carbide deposits of a carbon-rich body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.224", "6.224 Stand-ins of the hydrothermal and uranium deposits",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.223", "6.223 Stand-ins of the sedimentary and biogenic deposits",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.222", "6.222 Stand-ins of the phosphorus budget",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.236", "6.236 Stand-ins of the isotope record of a body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.227", "6.227 Stand-ins of the crust fields and the magmatic ore types",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.225", "6.225 Stand-ins of the accessory minerals of the asteroid taxon mixes",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.226", "6.226 Stand-ins of the evaporite sequence",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.210", "6.210 Stand-ins of where the mass an outer disk lost goes",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.211", "6.211 Stand-ins of the asteroid field two colliding rogue planets leave",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.214", "6.214 Stand-ins of the volatility depletion of a rocky body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.215", "6.215 Stand-ins of the nine added star elements",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.216", "6.216 Stand-ins of the minor oxides of a rocky body's rock",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.217", "6.217 Stand-ins of the host-scaled cloud temperatures and the hot-atmosphere trace gases",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.213", "6.213 Stand-ins of the species the disk condenses",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.197", "6.197 Stand-ins of the layers of helium-core and oxygen-neon white dwarfs",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.182", "6.182 Stand-ins of where a stored belt member lies",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.183", "6.183 Stand-ins of the class-by-domain matrix and the phase gate",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.189", "6.189 Stand-ins of the holes of the best-fit classifier",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.166", "6.166 Stand-ins of the interior viscosity ranges",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.164", "6.164 Stand-ins of the mass ratio of a companion",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.163", "6.163 Stand-ins of the helium-core white dwarf",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.162", "6.162 Stand-ins of the temperature a body took its shape at",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.161", "6.161 Stand-ins of the mass of an asteroid field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.160", "6.160 Stand-ins of the lumpy mesh of a small body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.159", "6.159 Stand-ins of the star stepper",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.158", "6.158 Stand-ins of the acceleration kernel",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.157", "6.157 Stand-ins of the galactic potential",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.155", "6.155 Stand-ins of the life readings",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.129", "6.129 Stand-ins of the strengths of the ice types",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.140", "6.140 Stand-ins of the gas disk of a satellite galaxy",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.141", "6.141 Stand-ins of the gas of a satellite galaxy by its distance from the host",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.94", "6.94 Stand-ins of the irregular zone",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.127", "6.127 Stand-ins of the high-gravity class line",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.128", "6.128 Stand-ins of the class lines of the train 6 epoch",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.105", "6.105 Stand-ins of the field dispersal",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.106", "6.106 Stand-ins of the field rates",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.107", "6.107 Stand-ins of the field composition",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.108", "6.108 Stand-ins of the light top-up field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.116", "6.116 Stand-ins of the resonance and chaotic-zone map of a belt",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.117", "6.117 Stand-ins of the history of a belt",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.124", "6.124 Stand-ins of the wiring of aluminium-26 at birth",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.130", "6.130 Stand-ins of the decay exponent after X-ray saturation",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.131", "6.131 Stand-ins of the halo mass function and the conditional halo",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.132", "6.132 Stand-ins of the reference black hole draw",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.133", "6.133 Stand-ins of the day-and-night state",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.134", "6.134 Stand-ins of the ocean cover law and the mantle's water store",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.146", "6.146 Stand-ins of the thick disk's ages",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.147", "6.147 Stand-ins of the chemically peculiar stars",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.148", "6.148 Stand-ins of the brightness of a ring and the dust that darkens it",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.138", "6.138 Stand-ins of the variable-star kinds",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.139", "6.139 Stand-ins of the carbon and S stars",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.145", "6.145 Stand-ins of the cluster maximum mass and cloud-shock disruption of the central ring",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.333", "6.333 Stand-ins of the nuclear ring (GEN.1846)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.334", "6.334 Stand-ins of the gas dispersion of the nuclear ring (GEN.1847)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.335", "6.335 Stand-ins of the halo globular clusters' radial law (GEN.297)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.336", "6.336 Stand-ins of the globular clusters' own bright floor (GEN.161)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.95", "6.95 Stand-ins of the belt sources",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.96", "6.96 Stand-ins of the irregular orbits",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.97", "6.97 Stand-ins of the belt origins",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.59", "6.59 Stand-ins of the comet species",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.127", "6.127 Stand-ins of the architecture's losses",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.219", "6.219 Stand-ins of the water and carbon a mantle stores",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.234", "6.234 Stand-ins of the superionic boundaries of water and ammonia",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.257", "6.257 Stand-ins of the flavor tree's line weights and chances",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.237", "6.237 Stand-ins of the materials seen since the textbooks",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.238", "6.238 Known gaps kept as watch lines",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.239", "6.239 Stand-ins of the radiation field of a system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.240", "6.240 Stand-ins of the stellar wind of a system and a moon in its parent's field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.241", "6.241 Stand-ins of the dose from the radiation field",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.242", "6.242 Stand-ins of the drift and evaporation of the ices in the disk",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.243", "6.243 Stand-ins of the spacing of orbits against every neighbour",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.244", "6.244 Stand-ins of the secular exchange of a star's planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.245", "6.245 Stand-ins of the dissociation of MgSiO3 in the mantles of massive rocky planets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.246", "6.246 Stand-ins of the other suns in a planet's sky",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.250", "6.250 Stand-ins of a companion star's cut of a disk and its belts",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.247", "6.247 Stand-ins of the belt dust and comet influx of a planet",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.248", "6.248 Stand-ins of the day with every sun",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.249", "6.249 Stand-ins of the eclipses of a star by a body of the system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.251", "6.251 Stand-ins of the giant that controls a star's Jupiter-family comets",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.252", "6.252 Stand-ins of the effect ledger",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.253", "6.253 Stand-ins of the distance at which a comet turns active",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.254", "6.254 Stand-ins of the late supply a planet takes from the reservoirs of its system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.255", "6.255 Stand-ins of the late accretion the air reads from the system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.256", "6.256 Stand-ins of a companion star's secular forcing of a belt",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.258", "6.258 Stand-ins of the mutual inclination of the orbits of the stars of a multiple",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.259", "6.259 Stand-ins of the bright sources in a body's sky",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.260", "6.260 Stand-ins of the tide raised by every body of a system",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.261", "6.261 Stand-ins of the fudge table",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.262", "6.262 Stand-ins of the Kozai-Lidov pumping of moons",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.263", "6.263 Stand-ins of the phosphorus gases above 6000 K",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.264", "6.264 Stand-ins of the gas a close companion leaves a disk",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.270", "6.270 Stand-ins of the constants the GEN.945 audit shortlisted",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.271", "6.271 Stand-ins of the spin axis and obliquity under every body",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.276", "6.276 Stand-ins of the moons of planet size around the giants",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.277", "6.277 Stand-ins of the chain spacing test",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.278", "6.278 Stand-ins of the mutual tides of the stars of a pair",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.283", "6.283 Stand-ins of the nebula contour",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.284", "6.284 Stand-ins of the Kozai-Lidov screen of a planet",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.286", "6.286 Stand-ins of the white dwarf core and the accreted pollutant",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.287", "6.287 Stand-ins of the freezing curve of the sulfuric acid hydrates (GEN.1644)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.288", "6.288 Stand-ins of the temperature-pressure profile of a hot giant",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.289", "6.289 Stand-ins of the Class M abundance tiers (GEN.1704)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.290", "6.290 Stand-ins of the Bond albedo of a dry body's ground",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.291", "6.291 Stand-ins of the rogue planets that stay a pair",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.292", "6.292 Stand-ins of the shielding of a mixed air (GEN.444)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.293", "6.293 Stand-ins of the light through ice and snow (GEN.1726)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.294", "6.294 Stand-ins of the adaptations of life (GEN.1725)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.297", "6.297 Stand-in of the hosts of the asteroid vocabulary names",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.298", "6.298 Stand-ins of the growth of ice and snow on a world's water (GEN.1728)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ('6.6a', '6.6a Stand-ins of the white-dwarf cooling (GEN.742)',
     ('fill_id', 'kind', 'tier', 'tweak', 'what stands in', 'replaced_by')),
    ('6.6b', '6.6b Stand-ins of the infrared opacity, the radiative-convective column and its fitted table (GEN.715, GEN.717, GEN.718, GEN.850, GEN.851)',
     ('fill_id', 'kind', 'tier', 'tweak', 'what stands in (constant)', 'replaced_by')),
    ('6.6c', '6.6c Stand-ins of the greenhouse table above and below what it was fitted on (GEN.1238, GEN.1580, GEN.1588)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.123', '6.123 Stand-ins of the seven latitude bands (GEN.1108)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.173', '6.173 Stand-ins of the sprites of nebulae and remnants in the sky of a system (VIEW.28)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.169', '6.169 Stand-ins of the life census band for several living classes (TEST.435)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.167', '6.167 Stand-ins of the spread of ice-giant internal heat (GEN.1033)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.168', '6.168 Stand-ins of the envelope share of every body (GEN.1226)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.233', '6.233 Stand-ins of the jump of the solids at the snow line (GEN.1396)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.209', '6.209 Stand-in of the knee of an air that does not settle (GEN.1344)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.212', '6.212 Stand-ins of the direction of a magnetic dipole and the surface field of a star (GEN.1350)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.218', '6.218 Stand-ins of what a metal core is made of (GEN.1364)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.208', '6.208 Stand-in of the energy-limited efficiency of the water-loss history (GEN.1346)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.232', '6.232 Stand-ins of the nuclear pasta layer of a neutron star (GEN.1427)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.282', '6.282 Stand-in of the oxygen a mantle can hold in a deep hot air (GEN.1613)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.272', '6.272 Stand-ins of the clock, the calendar of eclipses and the lens of a body (GEN.1434)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.280', "6.280 Stand-ins of how wide the sources look in a body's sky (GEN.1434)",
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.281', '6.281 Stand-ins of the nitrogen the metal and the melt keep (GEN.1584)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.274', '6.274 Stand-ins of the heavy elements of a star and the metal-silicate split of a body (GEN.1371)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.285', '6.285 Stand-ins of the sulfur vapor curve (GEN.1564)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.295', '6.295 Stand-ins of the surface [Fe/H] of a star against its birth value (GEN.1623)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.296', '6.296 Stand-ins of the starlight an air takes before its reference level (GEN.1717)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.124a', '6.124a Stand-ins of the disk infall of the thin disk (GEN.1230, GEN.1242)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ('6.179a', '6.179a Stand-ins of the sky route of a system (VIEW.31)',
     ('fill_id', 'kind', 'tier', 'tweak', 'constant', 'knobs', 'validity', 'falsifier', 'replaced_by', 'evidence')),
    ("6.299", "6.299 Stand-ins of the liquid and volcano conditions of classes U, Y, A and X (GEN.1617)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.301", "6.301 Stand-ins of the photochemical loss of ammonia and methane (GEN.1732)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.302", "6.302 Stand-ins of a moon swept by the evection resonance (GEN.1750)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.300", "6.300 Stand-ins of the planet's Hill sphere against the bodies besides its host and of the moons' resonances (GEN.1449)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.303", "6.303 Stand-ins of the shape of a star's own comets (GEN.595)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.304", "6.304 Stand-ins of the scatter of a star's own snow line (GEN.1611)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.305", "6.305 Stand-ins of how far inside Blue a species' homeworld sits (POP.12, GEN.1772)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.306", "6.306 Stand-ins of the cosmic dust a planet's air takes in for the V8 layer (GEN.1542)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.307", "6.307 Stand-ins of the gas disk edge (GEN.1520)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.308", "6.308 Stand-ins of the vapor pressure of carbonyl sulfide, carbon disulfide and sulfur trioxide, and the gases with no law (GEN.1794)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.309", "6.309 Stand-ins of the water-limited silicate weathering (GEN.1403)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.310", "6.310 Stand-ins of the dry-surface carbonate buffer (GEN.1767)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.313", "6.313 Stand-ins of the shocks of a world's history (GEN.1746)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.314", "6.314 Stand-ins of the life ages (GEN.1746)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.316", "6.316 Stand-ins of the infrared strengths of the minor gases (GEN.1621)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.317", "6.317 Stand-ins of the deep branch of a giant's profile (GEN.1577)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.318", "6.318 Stand-ins of the adaptation record (GEN.1808)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.319", "6.319 Stand-ins of the sulfur a lava world's melt holds (GEN.1814)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.320", "6.320 Stand-ins of the adaptations of the chemical-energy classes (GEN.1811)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.321", "6.321 Stand-ins of the pressure of a habitat (GEN.1819)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.322", "6.322 Stand-ins of the carbon a biosphere buries (GEN.1821)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.323", "6.323 Stand-ins of the life of a sealed ocean (GEN.1822, GEN.1823)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.324", "6.324 Stand-ins of the oxygen of a sealed ocean (GEN.1824)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.325", "6.325 Stand-ins of the fuel of a sealed ocean's life (GEN.1825)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.326", "6.326 Stand-ins of what a mass extinction does to the animals and the civilization (GEN.1746 slice 4)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.327", "6.327 Stand-ins of a comet's coma (GEN.455)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.328", "6.328 Stand-ins of an airless body's exosphere (GEN.455)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.329", "6.329 Stand-ins of the white dwarf binaries (GEN.707)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.330", "6.330 Stand-ins of the white dwarf merger products (GEN.708)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.331", "6.331 Stand-ins of the blue stragglers (GEN.326)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.332", "6.332 Stand-ins of the size of a dwarf galaxy (GEN.612)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.339", "6.339 Stand-ins of the superbubble factor (GEN.392)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.337", "6.337 Stand-ins of the black hole mass trend (GEN.554)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.338", "6.338 Stand-in of the heaviest star that holds planets (GEN.1866)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.341", "6.341 Stand-ins of the galactic tide and the passing stars on a system's edge (GEN.1466)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.340", "6.340 Stand-ins of the compact binaries of the globular clusters (GEN.330)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.342", "6.342 Stand-ins of the oxidation of a belt's dry material (GEN.475)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.343", "6.343 Stand-ins of the giant's circumplanetary disk (GEN.1977)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.344", "6.344 Stand-ins of the lightest satellite of a small body (GEN.1996)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.345", "6.345 Stand-ins of the pair of near-equal small bodies (GEN.2004)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.346", "6.346 Stand-ins of the moons of the large trans-Neptunian bodies (GEN.2049, GEN.2050, GEN.2051)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.347", "6.347 Stand-ins of the satellite of a large small body (GEN.2002)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.351", "6.351 Stand-ins of the life power budget (GEN.2225 to GEN.2227)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.349", "6.349 Stand-ins of the aerial habitat and the pressure-aware heat limit (GEN.2092, GEN.2093)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.350", "6.350 Fiction-based values (F designations, Boss 12-19)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.353", "6.353 Stand-ins of the one air-loss law (star pull, hydrodynamic outflow, Jeans escape per species, GEN.2213 and GEN.2204)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.352", "6.352 Stand-ins of the phosphorus supply law (nutrient supply, GEN.2131)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.355", "6.355 Stand-ins of the giant classes by composition (GEN.2218 to GEN.2224)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.356", "6.356 Stand-ins of Roche-lobe overflow (GEN.2214)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.357", "6.357 Stand-ins of the tidal spiral-in of close planets (GEN.2215)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.358", "6.358 Stand-ins of the wind and ejection erosion of an unshielded air (GEN.2216)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
    ("6.359", "6.359 Stand-ins of the lid a body's air is made on (GEN.2008)",
     ("fill_id", "kind", "tier", "tweak", "constant", "knobs", "validity", "falsifier", "replaced_by", "evidence")),
)
"""tuple: Each registry table: the plan's section number, its title here, the columns that go in the list."""

UNREAD_COLUMN = "Not read yet (item)"
"""str: A column of every table in the list: the item that will wire a row whose constants nothing in the app reads yet
(`wiring-register.md`, GEN.754), or a dash."""

EVIDENCE_COLUMN = "Evidence status (GEN.1428)"
"""str: The column after the tweak-level columns of every table in the list: whether the thing was seen (`STATUSES`)."""

BURN_DOWN_COLUMN = "Burn-down (GEN.946)"
"""str: The last column of every table in the list: what a row at tweak level L3 or L4 needs before it can go (`burn-down-register.md`:
`no data` or `replace` with the item), or a dash."""


def _unwrap(cell):
    """A register cell without the one pair of backticks that wraps it (a row ID may end in a backtick of its own, as `6.3a:`--rogues``)."""
    cell = cell.strip()
    return cell[1:-1].strip() if len(cell) > 1 and cell[0] == "`" and cell[-1] == "`" else cell


def unread_rows(text):
    """
    The registry rows that the wiring register (GEN.754) says nothing in the app reads yet.

    Returns:
        dict: `"{section}:{fill_id}"` to the item that will wire it, or `by design`.
    """
    found = {}
    for line in text.splitlines():
        cells = [_unwrap(cell) for cell in line.strip().strip("|").split("|")]
        if line.startswith("|") and len(cells) == 4 and cells[0] == "row":
            found[cells[1]] = cells[2]
    return found


def burn_down_rows(text):
    """
    The burn-down register's lines (GEN.946).

    Returns:
        dict: `"{section}:{fill_id}"` to `(disposition, item, reason)`; the disposition is `no data`, `replace` or `replaced`.
    """
    found = {}
    for line in text.splitlines():
        cells = [_unwrap(cell) for cell in line.strip().strip("|").split("|")]
        if line.startswith("|") and len(cells) == 4 and cells[1] in ("no data", "replace", "replaced"):
            found[cells[0]] = (cells[1], cells[2], cells[3])
    return found


def evidence_rows(text):
    """
    The evidence register's lines (GEN.1428).

    Returns:
        dict: `"{section}:{fill_id}"` to `(status, note)`. A key `"{section}:*"` sets the status of every row of that section whose tier is T1 or T2.
    """
    found = {}
    for line in text.splitlines():
        cells = [_unwrap(cell) for cell in line.strip().strip("|").split("|")]
        if line.startswith("|") and len(cells) == 3 and cells[1] in {name for name, _ in STATUSES}:
            found[cells[0]] = (cells[1], cells[2])
    return found


def status_of(number, row, tier, register):
    """The evidence status of a registry row: its own line in the register, else its section's line for a row at tier T1 or T2, else `DEFAULT_STATUS`."""
    own = register.get(f"{number}:{row[0]}")
    if own:
        return own[0]
    section = register.get(f"{number}:*")
    if section and re.match(r"T[12]\b", tier):
        return section[0]
    return DEFAULT_STATUS


def evidence_problems(tables, register):
    """The lines of the evidence register that name no registry row or section, one sentence each."""
    ids = {f"{number}:{row[0]}" for key, number, _, _ in sections() if key in tables for row in tables[key][1]}
    sections_ = {f"{number}:*" for _, number, _, _ in sections()}
    return [f"the evidence register names {key}, which is not a registry row or section" for key in register if key not in ids | sections_]


def _cells(line):
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def section_key(number, title):
    """
    The key of a registry table in `registry_tables`: its section number, or its full title when the plan numbers two tables alike (6.127 and
    6.134 each head two tables), so no table is read twice and none is left out.
    """
    return number if sum(1 for n, _, _ in SECTIONS if n == number) == 1 else title


def sections():
    """`[(key, number, title, columns)]` for every registry table, in the order the list prints them."""
    return [(section_key(number, title), number, title, columns) for number, title, columns in SECTIONS]


def registry_tables(text):
    """
    Every registry table of the plan.

    Returns:
        dict: Section key to `(header, rows)` (the key is the section number, or the title where two tables share a number: `section_key`);
            `header` the list of column names and `rows` lists of cells. Rows whose cell count differs from the header are returned too (the
            test names them).
    """
    tables, section, heading_text, lines = {}, None, "", text.splitlines()
    wanted = {number for number, _, _ in SECTIONS}
    i = 0
    while i < len(lines):
        line = lines[i]
        heading = re.match(r"#{2,4} (\d+\.\d+[a-z]?)\b(.*)", line)
        if heading:
            section, heading_text = heading.group(1), line.lstrip("#").strip()
        if section in wanted and line.startswith("|") and i + 1 < len(lines) and lines[i + 1].startswith("|---"):
            options = [(k, title) for k, number, title, _ in sections() if number == section]
            key = options[0][0] if len(options) == 1 else next((k for k, title in options if heading_text.startswith(title)), None)
            if key is not None and key not in tables:
                header, rows, i = _cells(line), [], i + 2
                while i < len(lines) and lines[i].startswith("|"):
                    rows.append(_cells(lines[i]))
                    i += 1
                tables[key] = (header, rows)
                continue
        i += 1
    return tables


def problems(tables):
    """The registry rows that lack a tier or a tweak, or that have the wrong number of cells, one sentence each."""
    found = []
    for key, number, _, _ in sections():
        if key not in tables:
            found.append(f"section {number} has no registry table")
            continue
        header, rows = tables[key]
        lowered = [name.lower() for name in header]
        if "tier" not in lowered or "tweak" not in lowered:
            found.append(f"section {number} has no Tier and Tweak columns")
            continue
        if not rows:
            found.append(f"section {number} has no rows")
        tier_at, tweak_at = lowered.index("tier"), lowered.index("tweak")
        for row in rows:
            if len(row) != len(header):
                found.append(f"{number} row {row[0]!r}: {len(row)} cells for {len(header)} columns")
                continue
            if not TIER_CODE.match(row[tier_at]) or len(set(re.findall(r"T\d+", row[tier_at])) - {t for t, _, _ in TIERS}):
                found.append(f"{number} row {row[0]!r}: tier {row[tier_at]!r} is not T1 to T9")
            if not TWEAK_CODE.fullmatch(row[tweak_at]):
                found.append(f"{number} row {row[0]!r}: tweak {row[tweak_at]!r} is not L0 to L4")
    return found


def _first_option(text):
    """The first-ranked option of a "Fill (ranked)" cell (`1 ... 2 ...`), or the cell when it is not ranked."""
    match = re.match(r"1 (.*?)(?: 2 [A-Z`(].*)?$", text)
    return match.group(1).strip() if match else text


def _counts(tables):
    """The number of rows at each tier and each tweak, counting the first code of a cell."""
    tier_count = {code: 0 for code, _, _ in TIERS}
    tweak_count = {code: 0 for code, _, _ in TWEAKS}
    cross = {(t, w): 0 for t, _, _ in TIERS for w, _, _ in TWEAKS}
    total = 0
    for key, _, _, _ in sections():
        header, rows = tables[key]
        lowered = [name.lower() for name in header]
        for row in rows:
            tier, tweak = TIER_CODE.match(row[lowered.index("tier")]).group(0), row[lowered.index("tweak")]
            tier_count[tier] += 1
            tweak_count[tweak] += 1
            cross[(tier, tweak)] += 1
            total += 1
    return total, tier_count, tweak_count, cross


def render(plan_text, wiring_text="", burn_down_text="", evidence_text=""):
    """The text of the list; `wiring_text` is the wiring register, which fills the column of rows nothing reads yet, and
    `burn_down_text` the burn-down register, which fills the last column, and `evidence_text` the evidence register, which sets the status column."""
    tables = registry_tables(plan_text)
    register = evidence_rows(evidence_text)
    unread = unread_rows(wiring_text)
    burn_down = burn_down_rows(burn_down_text)
    bad = problems(tables) + evidence_problems(tables, register)
    if bad:
        raise SystemExit("the registry is not complete:\n  " + "\n  ".join(bad))
    total, tier_count, tweak_count, cross = _counts(tables)
    status_count = {name: 0 for name, _ in STATUSES}
    for key, number, _, _ in sections():
        header, rows = tables[key]
        tier_at = [name.lower() for name in header].index("tier")
        for row in rows:
            status_count[status_of(number, row, row[tier_at], register)] += 1
    out = [
        "# Every stand-in value, with its source tier and its tweak level (GEN.725)",
        "",
        "Status: generated from the stand-in registry of [gap-filling-plan.md](gap-filling-plan.md) by `scripts/build_stand_in_values.py`;"
        " do not edit it by hand (`python scripts/build_stand_in_values.py --write` rewrites it, and a test fails when it differs"
        " from the registry). The tier and the tweak level of each row are the registry's; a row's owner confirms them.",
        "",
        "A stand-in is any value that is not a verified measurement of the thing it stands for. Every one carries two labels"
        " (Boss, 3:40 PM EDT on 2026-10-24; the tweak scale decided 4:01 PM EDT): **where its number came from** (the source tier)"
        " and **how far it was bent to give the outcome wanted** (the tweak level). Any change that adds a stand-in adds its row"
        " to the registry with both labels in the same pull request.",
        "",
        "Where tweaks go (Boss, 8:47 PM EST on 2026-11-16): a tweak toward a wanted outcome reshapes a registered stand-in that already"
        " exists (its value, its curve or its tier dial) rather than adding a modifier on top of sourced physics. Only when no"
        " registered stand-in carries the quantity is a new one added, with its tier and tweak level, and then it is the stand-in"
        " that bends, never the sourced law.",
        "",
        f"There are {total} rows below. A row may be a family of values (a recipe table, a set of bands); its tier cell then names the tier"
        " of each part, and its tweak is the highest level any part has.",
        "",
        "## The source tiers",
        "",
        "| Tier | Name | Meaning |",
        "|---|---|---|",
    ]
    out += [f"| {code} | {name} | {meaning} |" for code, name, meaning in TIERS]
    out += ["", "Unverified and guessed tiers may be tweaked to hit target probabilities (Boss, 3:40 PM EDT on 2026-10-24).",
            "", "## The tweak levels", "", "| Level | Name | Meaning |", "|---|---|---|"]
    out += [f"| {code} | {name} | {meaning} |" for code, name, meaning in TWEAKS]
    out += ["", "## The evidence status (GEN.1428)", "",
            "The tier says how good the source of a number is; the **evidence status** says whether the thing the row stands for has been seen"
            " (Boss, 10:55 AM EST on 2026-11-08). A row is `predicted only` until [evidence-register.md](evidence-register.md) records, from its source, that"
            " the thing was observed in a planet or in a lab, or that its detection is disputed.",
            "", "| Status | Meaning | Rows |", "|---|---|---|"]
    out += [f"| {name} | {meaning} | {status_count[name]} |" for name, meaning in STATUSES]
    out += ["", "## How many rows are at each tier and tweak level", "",
            "| Tier | " + " | ".join(code for code, _, _ in TWEAKS) + " | All |",
            "|---|" + "---|" * (len(TWEAKS) + 1)]
    for code, _, _ in TIERS:
        out.append(f"| {code} | " + " | ".join(str(cross[(code, w)]) for w, _, _ in TWEAKS) + f" | {tier_count[code]} |")
    out.append("| All | " + " | ".join(str(tweak_count[w]) for w, _, _ in TWEAKS) + f" | {total} |")
    out += [
        "",
        "## How the labels were given",
        "",
        "- **Tier** follows the kind of the fill and the evidence label of its inputs: a derived (D) fill from a source we read is T1 or"
        " T2; a bracket (B) is T2 or T3 by how many sources agree and whether we opened them; a theory (T) fill is T5 to T7 by how"
        " much of the physics is derived and how much inferred; a placeholder (P) with no source is T4 or, when physics argues its"
        " size, T6 or T7. Rows whose parts differ list each part.",
        "- **Tweak** is L0 unless the value was moved after the fact. The L3 rows (hand-tuned against a sweep) are the mantle redox"
        " laws AT.a1 and a2, the atmosphere draw AT.b5, BC6 and AM19 (the exobase ratios); the L2 row is AM10 (the alkali"
        " activity, tuned to [R2380]); L1 rows are nudged inside the source's error bar. No row is L4: a row at L4 needs the"
        " item that justified it.",
        "- The recipe rows of the atmosphere draw (`atmosphere_recipes_data.py`) are not rows here one by one. Those that carry a"
        " tuning target in `tuning_targets.json` (a3, a4, e1, f5, f7, k1 to k5, k7, o2) are L2: their weights were tuned to a published"
        " statistic.",
        "",
    ]
    for key, number, title, columns in sections():
        header, rows = tables[key]
        out += [f"## {title}", "", "| " + " | ".join(columns + (EVIDENCE_COLUMN, UNREAD_COLUMN, BURN_DOWN_COLUMN)) + " |", "|" + "---|" * (len(columns) + 3)]
        for row in rows:
            cells = dict(zip(header, row))
            shown = [(_first_option(cells[name]) if name == "Fill (ranked)" else cells[name]) for name in columns]
            shown.append(status_of(number, row, cells["tier"] if "tier" in cells else cells["Tier"], register))
            shown.append(unread.get(f"{number}:{row[0]}", "-"))
            disposition = burn_down.get(f"{number}:{row[0]}")
            shown.append("-" if disposition is None else disposition[0] + (f" ({disposition[1]})" if disposition[1] != "-" else ""))
            out.append("| " + " | ".join(shown) + " |")
        out.append("")
    return "\n".join(out).rstrip("\n") + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed list differs from the registry")
    args = parser.parse_args(argv)
    with open(PLAN, encoding="utf-8") as handle, open(WIRING, encoding="utf-8") as wiring, \
            open(BURN_DOWN, encoding="utf-8") as burn_down, open(EVIDENCE, encoding="utf-8") as evidence:
        text = render(handle.read(), wiring.read(), burn_down.read(), evidence.read())
    if args.check:
        current = open(OUT, encoding="utf-8").read() if os.path.exists(OUT) else ""
        if current != text:
            print("docs/design/research/stand-in-values.md is out of date; run python scripts/build_stand_in_values.py", file=sys.stderr)
            return 1
        return 0
    with open(OUT, "w", encoding="utf-8") as handle:
        handle.write(text)
    print(f"wrote {os.path.relpath(OUT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
