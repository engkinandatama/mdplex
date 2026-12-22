"""Edits to GROMACS topology text."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

_MARKER = "[ moleculetype ]"


def add_position_restraints(top: str, blocks: Sequence[Mapping[str, Sequence[int]]]) -> str:
    """Add restraint sections to each molecule type.

    `blocks` has one entry per molecule type, in file order. Each entry maps a
    macro, such as POSRES_BACKBONE, to zero-based atom indices in that molecule.
    """
    head, *molecules = top.split(_MARKER)
    if len(molecules) != len(blocks):
        raise ValueError(f"found {len(molecules)} molecule types, expected {len(blocks)}")
    parts = [head]
    for index, (molecule, block) in enumerate(zip(molecules, blocks, strict=True)):
        text = "".join(_section(macro, atoms) for macro, atoms in block.items() if atoms)
        if text and index == len(molecules) - 1:
            # The last molecule type is followed by the [ system ] section.
            body, system = molecule.split("[ system ]")
            parts.append(f"{body}{text}\n[ system ]{system}")
        else:
            parts.append(molecule + text)
    return _MARKER.join(parts)


def sort_pairs(top: str) -> str:
    """Sort the rows of every [ pairs ] section; Interchange writes them in random order."""
    lines = top.split("\n")
    start = 0
    while "[ pairs ]" in lines[start:]:
        start = lines.index("[ pairs ]", start) + 1
        while lines[start].startswith(";"):
            start += 1
        end = start
        while end < len(lines) and lines[end].strip():
            end += 1
        lines[start:end] = sorted(lines[start:end], key=lambda row: [int(x) for x in row.split()])
        start = end
    return "\n".join(lines)


def _section(macro: str, atoms: Sequence[int]) -> str:
    rows = "\n".join(f"{index + 1} 1 POSRES_FC POSRES_FC POSRES_FC" for index in atoms)
    return f"\n#ifdef {macro}\n[ position_restraints ]\n{rows}\n#endif\n\n"
