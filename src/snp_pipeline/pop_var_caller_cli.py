"""Which subcommands the checked-out pop_var_caller has.

The toolkit follows the caller's current branch, whose command line changes as
it is developed. A workflow written against subcommands the checkout no longer
has asks the binary's ``--help`` first and refuses before it runs anything,
naming what is missing and what the binary does have.
"""

from __future__ import annotations

import re
from collections.abc import Sequence

from snp_pipeline.errors import InputValidationError

# clap lists each subcommand on its own line under "Commands:", indented, with
# its description after two or more spaces.
_COMMANDS_HEADING = "Commands:"
_SUBCOMMAND_LINE = re.compile(r"^\s+([a-z][a-z0-9-]*)(?:\s{2,}|$)")


def subcommands(help_text: str) -> frozenset[str]:
    """The subcommands a clap ``--help`` lists; none if it has no Commands section."""
    names: set[str] = set()
    in_commands = False
    for line in help_text.splitlines():
        if line.strip() == _COMMANDS_HEADING:
            in_commands = True
            continue
        if not in_commands:
            continue
        if not line.strip():
            break
        match = _SUBCOMMAND_LINE.match(line)
        if match:
            names.add(match.group(1))
    return frozenset(names)


def require_subcommands(
    help_text: str, needed: Sequence[str], *, workflow: str, code: str
) -> None:
    """Refuse a workflow whose subcommands the checked-out pop_var_caller lacks."""
    available = subcommands(help_text)
    missing = [name for name in needed if name not in available]
    if not missing:
        return
    raise InputValidationError(
        f"{workflow} runs pop_var_caller {', '.join(missing)}, which the checked-out "
        f"pop_var_caller does not have (it has: {', '.join(sorted(available)) or 'none'}). "
        "This workflow is parked until the toolkit is adapted to the caller's current "
        "command line.",
        code=code,
        context={"missing": missing, "available": sorted(available)},
    )
