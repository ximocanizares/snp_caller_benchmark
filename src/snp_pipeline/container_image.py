"""A container image's identity, as ``<engine> image inspect`` reports it.

The caller runner and the HipSTR runner both record the immutable id and
digest of the image a run used. podman 5 prints the image object for
``--format '{{json .}}'``; podman 4 (Debian 12's 4.3) a list holding it. Both
name one image, and either is read here; each runner reports a failure with
its own codes.
"""

from __future__ import annotations

import json

INSPECT_FORMAT = "{{json .}}"


def image_inspect_command(engine: str, image: str) -> list[str]:
    """The command that prints ``image``'s description as one JSON value."""
    return [engine, "image", "inspect", "--format", INSPECT_FORMAT, image]


def parse_image_inspection(text: str) -> dict[str, str]:
    """``container_image_id`` and ``container_image_digest`` from what the
    inspection printed, stripped (either may be empty: the caller decides).

    Raises ValueError when the text is not one image's description.
    """
    payload = json.loads(text)
    if isinstance(payload, list):
        if len(payload) != 1:
            raise ValueError(f"the inspection lists {len(payload)} images, not one")
        payload = payload[0]
    if not isinstance(payload, dict):
        raise ValueError(f"the inspection printed {type(payload).__name__}, not an image")
    try:
        return {
            "container_image_id": str(payload["Id"]).strip(),
            "container_image_digest": str(payload["Digest"]).strip(),
        }
    except KeyError as exc:
        raise ValueError(f"the image description has no {exc.args[0]}") from exc
