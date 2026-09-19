from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import Any

import yaml

from snp_pipeline.errors import InputValidationError


def load_config(config_path: str | Path, overrides: dict[str, Any] | None = None) -> dict[str, Any]:
    """Load configuration from YAML and apply dotted-path overrides.

    Args:
        config_path: Path to the YAML configuration file.
        overrides: Optional dictionary where keys are dotted paths
            (for example, "runtime.log_level").

    Returns:
        The effective configuration dictionary.

    Raises:
        InputValidationError: If the file or an override is invalid.
    """
    path = Path(config_path)
    if not path.exists():
        raise InputValidationError(
            f"Configuration file not found: {path}",
            code="CONFIG_FILE_MISSING",
            context={"path": str(path)},
        )

    try:
        with path.open("r", encoding="utf-8") as handle:
            data = yaml.safe_load(handle)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read configuration file {path}: {exc}",
            code="CONFIG_FILE_UNREADABLE",
            context={"path": str(path)},
        ) from exc
    except yaml.YAMLError as exc:
        raise InputValidationError(
            f"Invalid YAML in configuration file {path}: {exc}",
            code="CONFIG_YAML_INVALID",
            context={"path": str(path)},
        ) from exc

    if not isinstance(data, dict):
        raise InputValidationError(
            "Configuration root must be a mapping.",
            code="CONFIG_ROOT_INVALID",
            context={"path": str(path)},
        )

    config: dict[str, Any] = deepcopy(data)

    if not overrides:
        return config

    for dotted_key, value in overrides.items():
        _set_existing_dotted_path(config, dotted_key, value)

    return config


def _set_existing_dotted_path(config: dict[str, Any], dotted_key: str, value: Any) -> None:
    parts = dotted_key.split(".")
    if not all(parts):
        raise InputValidationError(
            f"Invalid override path: '{dotted_key}'",
            code="CONFIG_OVERRIDE_PATH_INVALID",
            context={"override": dotted_key},
        )

    current: Any = config
    for part in parts[:-1]:
        if not isinstance(current, dict) or part not in current:
            raise InputValidationError(
                f"Unknown override path: '{dotted_key}'",
                code="CONFIG_OVERRIDE_UNKNOWN",
                context={"override": dotted_key},
            )
        current = current[part]

    last = parts[-1]
    if not isinstance(current, dict) or last not in current:
        raise InputValidationError(
            f"Unknown override path: '{dotted_key}'",
            code="CONFIG_OVERRIDE_UNKNOWN",
            context={"override": dotted_key},
        )

    current[last] = value
