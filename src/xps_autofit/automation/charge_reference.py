"""Which fitted line is the charge reference of a recipe.

A component gets the recipe's name when it lies in the window of that candidate.  On a
charged sample the reference line may have left its window and a neighbour may have
moved in, so the name alone does not identify it.  Charging moves all lines of a region
together; the pattern of the lines therefore tells which one is the reference.
"""

from __future__ import annotations

from collections.abc import Sequence

from ..core.fitting import Component
from ..core.region import RegionSpec
from .model_selection import assign_candidates

SMALL_SHARE = 0.1
"""A line below this share of the region's area is not proposed as the reference, and is
doubted when it has the name: shoulders and spurious lines of a fit are that small."""


def pick_reference(
    components: Sequence[Component], region: RegionSpec, name: str | None, value: float
) -> tuple[Component | None, str]:
    """The component to put at ``value`` and, when the choice needs a look, the reason.

    Each main component is tried as the reference: at ``value`` it leaves some area of
    the region in the windows of the other candidates, matched one to one.  The
    component called ``name`` is used unless another one leaves more, or is missing.
    Without a name or without that candidate in the region the choice is the named
    component or the largest line, as nothing can be compared.
    """
    majors = [c for c in components if not c.is_minor]
    if not majors:
        return None, ""
    largest = max(majors, key=lambda c: c.area)
    named = next((c for c in majors if name and c.label.lower() == name.lower()), None)
    others = [c for c in region.candidates if not name or c.label.lower() != name.lower()]
    if len(others) == len(region.candidates):
        return named or largest, ""

    def explained(ref: Component) -> float:
        rest = [c for c in majors if c is not ref]
        found = assign_candidates([c.center + value - ref.center for c in rest], others)
        return ref.area + sum(c.area for c, cand in zip(rest, found) if cand is not None)

    small = SMALL_SHARE * sum(c.area for c in majors)
    best = max(
        (c for c in majors if c.area >= small or c is largest),
        key=lambda c: (explained(c), c.area),
    )
    if named is None:
        why = f"no line in the window of {name}"
    elif explained(named) < explained(best):
        why = f"{named.label} at {named.center:.2f} eV leaves part of the region unexplained"
    elif named.area < small:
        share = named.area / small * SMALL_SHARE
        return named, (
            f"{named.label} at {named.center:.2f} eV has only {share:.0%} of the area and may "
            f"belong to the line at {largest.center:.2f} eV"
        )
    else:
        return named, ""
    return best, f"{why}; the line at {best.center:.2f} eV fits the recipe best"
