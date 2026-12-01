"""ASGI entrypoint for the public SpliceGraph research deployment."""

from pathlib import Path

from splicegraph.api import create_app
from splicegraph.config import Settings

data = Path(__file__).resolve().parent / "data"
app = create_app(
    Settings(mode="hosted", release_root=data / "releases", trust_key=data / "release-public.pem")
)
