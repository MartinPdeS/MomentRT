"""Isolate interruptible Studio solves from the local HTTP server."""

from __future__ import annotations
import json
from multiprocessing.connection import Connection
from typing import Any
from plotly.utils import PlotlyJSONEncoder
import MomentRT.studio


def run_simulation(*, project: dict[str, Any], channel: Connection) -> None:
    """Stream progress and the serialized solution from an isolated process.

    Parameters
    ----------
    project : dict
        Studio model in millimeters, milliwatts and nanometers.
    channel : Connection
        Write end of the parent process pipe.
    """
    with channel:
        try:
            result = MomentRT.studio.evaluate(
                project=project,
                action="solve",
                progress=lambda stage: channel.send_bytes(json.dumps({"stage": stage}).encode()),
            )
            channel.send_bytes(json.dumps({"result": result}, cls=PlotlyJSONEncoder).encode())
        except Exception as error:
            channel.send_bytes(json.dumps({"error": str(error)}).encode())
