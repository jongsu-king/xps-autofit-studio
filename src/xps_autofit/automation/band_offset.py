"""Band offsets of a heterojunction by Kraut's method.

The core-level-to-VBM distance of each material is a bulk property: measure it on a
thick film of each (core level ``C`` and valence-band maximum ``V``, both binding
energies), then measure both core levels at the interface (a film of A thin enough
to see B through it).  With ``D = C - V``

    E_VBM(A) - E_VBM(B) = (C_A - V_A) - (C_B - V_B) - (C_A,int - C_B,int)

on an energy scale increasing towards the vacuum level: positive means the
valence-band maximum of A lies above that of B.  Band bending and charging shift the
core levels and the VBM of a film together, so they drop out; what remains is the
alignment at the interface (Kraut et al., Phys. Rev. Lett. 44, 1620 (1980)).  With
both band gaps the conduction-band offset follows,
``E_CBM(A) - E_CBM(B) = Delta E_V + Eg_A - Eg_B``, and the type of the alignment.

Values come as numbers with an optional standard error, from a project file of a
fit (a component centre), from the JSON output of ``vbm`` / ``ups`` (VBMs) or of
``reels`` (band gaps).  Errors are
added in quadrature; a missing error counts as zero and is noted.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


class BandOffsetError(ValueError):
    """A value cannot be read or the inputs are inconsistent."""


_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_VALUE = re.compile(rf"^\s*({_NUMBER})\s*(?:(?:\+/?-|±|,)\s*({_NUMBER}))?\s*$")


@dataclass(frozen=True)
class Value:
    value: float
    err: float | None = None
    source: str = ""

    def __str__(self) -> str:
        err = f" ± {self.err:.3f}" if self.err is not None else ""
        return f"{self.value:.3f}{err}"

    def to_dict(self) -> dict[str, Any]:
        return {"value": self.value, "err": self.err, "source": self.source}


def parse_value(text: str | float | Value, kind: str = "core") -> Value:
    """``932.40``, ``932.40+-0.02``, ``932.40±0.02`` or ``932.40,0.02``; or
    ``FILE[:COMPONENT]`` - a project JSON of a fit (``kind="core"``: the centre of the
    component, or of the largest one), the JSON output of ``vbm`` / ``ups``
    (``kind="vbm"``) or of ``reels`` (``kind="gap"``: the linear-onset band gap)."""
    if isinstance(text, Value):
        return text
    if isinstance(text, int | float):
        return Value(float(text))
    m = _VALUE.match(text)
    if m:
        err = None if m.group(2) is None else abs(float(m.group(2)))
        return Value(float(m.group(1)), err)
    path, sep, label = text.rpartition(":")
    if sep and Path(path).is_file():
        p = Path(path)
    elif Path(text).is_file():  # no component, or a colon in the path (C:\\...)
        p, label = Path(text), ""
    elif kind == "gap":
        raise BandOffsetError(f"band gap {text!r} is neither a number nor a reels JSON file")
    else:
        raise BandOffsetError(f"{text!r} is neither a number nor a file")
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise BandOffsetError(f"cannot read {p}: {exc}") from None
    if kind == "gap":
        return _from_json(data, p, label, "band_gap_eV", "band_gap_err", "band gap")
    if kind == "vbm":
        return _from_json(data, p, label, "vbm_eV", "vbm_err", "VBM")
    return _from_project(data, p, label)


def _from_project(data: Any, path: Path, label: str) -> Value:
    try:
        comps = data["selection"]["best"]["fit"]["components"]
    except (KeyError, TypeError):
        raise BandOffsetError(f"{path} is not a project file of a fit") from None
    majors = [c for c in comps if not c.get("is_minor")]
    if not majors:
        raise BandOffsetError(f"{path} has no components")
    if label:
        found = [c for c in majors if c["label"] == label] or [
            c for c in majors if c["label"].lower() == label.lower()
        ]
        if not found:
            names = ", ".join(c["label"] for c in majors)
            raise BandOffsetError(f"{path} has no component {label!r} (it has {names})")
        comp = found[0]
    else:
        comp = max(majors, key=lambda c: c.get("area") or 0.0)
    err = comp.get("center_err")
    return Value(
        float(comp["center"]),
        None if err is None or not math.isfinite(err) else float(err),
        f"{path.name}:{comp['label']}",
    )


def _from_json(data: Any, path: Path, which: str, key: str, err_key: str, what: str) -> Value:
    """One ``key`` value of the JSON output of ``vbm``, ``ups`` or ``reels`` (a list of
    results or one), chosen by spectrum name when there are several."""
    items = data if isinstance(data, list) else [data]
    found = [d for d in items if isinstance(d, dict) and d.get(key) is not None]
    if which:
        found = [d for d in found if d.get("spectrum") == which]
    if not found:
        raise BandOffsetError(f"{path} has no {what}" + (f" for {which!r}" if which else ""))
    if len(found) > 1:
        names = ", ".join(repr(d.get("spectrum")) for d in found)
        raise BandOffsetError(f"{path} has several {what}s ({names}); name one: FILE:SPECTRUM")
    d = found[0]
    return Value(float(d[key]), d.get(err_key), f"{path.name}:{d.get('spectrum', '')}")


@dataclass
class Material:
    name: str
    core: Value
    """Core level of the thick film (binding energy)."""
    vbm: Value
    """Valence-band maximum of the thick film (binding energy)."""
    gap: Value | None = None
    core_label: str = ""

    @property
    def distance(self) -> float:
        """Core level to VBM (eV)."""
        return self.core.value - self.vbm.value


def _quad(*errs: float | None) -> float:
    return math.sqrt(sum((e or 0.0) ** 2 for e in errs))


@dataclass
class BandOffset:
    a: Material
    b: Material
    interface_a: Value
    """Core level of A at the interface."""
    interface_b: Value
    """Core level of B at the interface."""
    notes: list[str] = field(default_factory=list)

    @property
    def core_difference(self) -> float:
        return self.interface_a.value - self.interface_b.value

    @property
    def valence_offset(self) -> float:
        """E_VBM(A) - E_VBM(B), positive when A's valence-band maximum is higher."""
        return self.a.distance - self.b.distance - self.core_difference

    @property
    def valence_offset_err(self) -> float:
        return _quad(
            self.a.core.err,
            self.a.vbm.err,
            self.b.core.err,
            self.b.vbm.err,
            self.interface_a.err,
            self.interface_b.err,
        )

    @property
    def conduction_offset(self) -> float | None:
        """E_CBM(A) - E_CBM(B) (needs both band gaps)."""
        if self.a.gap is None or self.b.gap is None:
            return None
        return self.valence_offset + self.a.gap.value - self.b.gap.value

    @property
    def conduction_offset_err(self) -> float | None:
        if self.a.gap is None or self.b.gap is None:
            return None
        return math.hypot(self.valence_offset_err, _quad(self.a.gap.err, self.b.gap.err))

    @property
    def interface_vbm(self) -> tuple[float, float]:
        """Binding energies of the two VBMs at the interface (A, B)."""
        return (
            self.interface_a.value - self.a.distance,
            self.interface_b.value - self.b.distance,
        )

    @property
    def alignment(self) -> str | None:
        """``straddling (type I)``, ``staggered (type II)`` or ``broken gap (type
        III)`` (needs both band gaps)."""
        dc = self.conduction_offset
        if dc is None or self.a.gap is None or self.b.gap is None:
            return None
        dv = self.valence_offset
        # energies relative to B's VBM
        va, ca, vb, cb = dv, dv + self.a.gap.value, 0.0, self.b.gap.value
        if va > cb or vb > ca:
            return "broken gap (type III)"
        if (dv >= 0) != (dc >= 0) or dv == 0 or dc == 0:
            return "straddling (type I)"
        return "staggered (type II)"

    def describe(self) -> list[str]:
        a, b = self.a.name, self.b.name
        dv, err = self.valence_offset, self.valence_offset_err
        where = "above" if dv >= 0 else "below"
        lines = [
            f"{a}: core - VBM = {self.a.core} - {self.a.vbm} = {self.a.distance:.3f} eV",
            f"{b}: core - VBM = {self.b.core} - {self.b.vbm} = {self.b.distance:.3f} eV",
            f"interface: {a} core {self.interface_a}, {b} core {self.interface_b}, "
            f"difference {self.core_difference:.3f} eV",
            f"valence-band offset E_VBM({a}) - E_VBM({b}) = {dv:+.3f} ± {err:.3f} eV "
            f"(the VBM of {a} lies {abs(dv):.3f} eV {where} that of {b})",
        ]
        dc = self.conduction_offset
        if dc is not None:
            where_c = "above" if dc >= 0 else "below"
            lines.append(
                f"conduction-band offset E_CBM({a}) - E_CBM({b}) = {dc:+.3f} ± "
                f"{self.conduction_offset_err:.3f} eV (the CBM of {a} lies {abs(dc):.3f} eV "
                f"{where_c} that of {b}); {self.alignment}"
            )
        va, vb = self.interface_vbm
        lines.append(f"VBMs at the interface (binding energy): {a} {va:.3f}, {b} {vb:.3f} eV")
        return lines + [f"note: {n}" for n in self.notes]

    def to_dict(self) -> dict[str, Any]:
        def material(m: Material) -> dict[str, Any]:
            return {
                "name": m.name,
                "core": m.core.to_dict(),
                "vbm": m.vbm.to_dict(),
                "gap": None if m.gap is None else m.gap.to_dict(),
                "core_to_vbm_eV": m.distance,
            }

        va, vb = self.interface_vbm
        return {
            "method": "Kraut",
            "a": material(self.a),
            "b": material(self.b),
            "interface": {
                "core_a": self.interface_a.to_dict(),
                "core_b": self.interface_b.to_dict(),
                "core_difference_eV": self.core_difference,
                "vbm_a_eV": va,
                "vbm_b_eV": vb,
            },
            "valence_offset_eV": self.valence_offset,
            "valence_offset_err": self.valence_offset_err,
            "conduction_offset_eV": self.conduction_offset,
            "conduction_offset_err": self.conduction_offset_err,
            "alignment": self.alignment,
            "convention": "E(A) - E(B), energies increasing towards the vacuum level",
            "notes": self.notes,
        }


def kraut_offset(
    a_core: str | float | Value,
    a_vbm: str | float | Value,
    b_core: str | float | Value,
    b_vbm: str | float | Value,
    interface_a: str | float | Value,
    interface_b: str | float | Value,
    *,
    a_gap: str | float | Value | None = None,
    b_gap: str | float | Value | None = None,
    a_name: str = "A",
    b_name: str = "B",
) -> BandOffset:
    """Kraut band offsets of A/B (module docstring); each value is a number, a
    ``"value+-err"`` string, a :class:`Value` or a file reference (:func:`parse_value`)."""
    a = Material(
        a_name,
        parse_value(a_core, "core"),
        parse_value(a_vbm, "vbm"),
        None if a_gap is None else parse_value(a_gap, "gap"),
    )
    b = Material(
        b_name,
        parse_value(b_core, "core"),
        parse_value(b_vbm, "vbm"),
        None if b_gap is None else parse_value(b_gap, "gap"),
    )
    ia, ib = parse_value(interface_a, "core"), parse_value(interface_b, "core")
    notes = []
    missing = [
        n
        for n, v in (
            (f"{a_name} core", a.core),
            (f"{a_name} VBM", a.vbm),
            (f"{b_name} core", b.core),
            (f"{b_name} VBM", b.vbm),
            (f"interface {a_name} core", ia),
            (f"interface {b_name} core", ib),
        )
        if v.err is None
    ]
    if missing:
        notes.append("no standard error for " + ", ".join(missing) + " (counted as 0)")
    for m in (a, b):
        if m.distance <= 0:
            raise BandOffsetError(
                f"{m.name}: the core level ({m.core.value:.2f} eV) must lie below the VBM "
                f"({m.vbm.value:.2f} eV) on the binding-energy scale"
            )
        if m.gap is not None and m.gap.value <= 0:
            raise BandOffsetError(f"{m.name}: the band gap must be positive")
    for m, i in ((a, ia), (b, ib)):
        shift = i.value - m.core.value
        if abs(shift) > 3.0:
            notes.append(
                f"{m.name}: the interface core level differs from the thick film by "
                f"{shift:+.2f} eV; check that both are the same line and charge reference"
            )
    if (a.gap is None) != (b.gap is None):
        notes.append("give both band gaps for the conduction-band offset")
    return BandOffset(a, b, ia, ib, notes)
