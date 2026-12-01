"""Acquire reviewed upstream releases and quarantine mismatched inputs."""

from __future__ import annotations

import hashlib
import json
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen


def digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def source_lock(path):
    entries = json.loads(Path(path).read_text())["files"]
    for name, entry in entries.items():
        if (
            Path(name).name != name
            or len(entry["sha256"]) != 64
            or any(not url.startswith("https://") for url in entry["urls"])
            or not entry["terms"]
        ):
            raise ValueError(f"Invalid source lock entry for {name}")
    return entries


def verify_sources(root, lock):
    root = Path(root)
    entries = source_lock(lock)
    for name, entry in entries.items():
        path = root / name
        if not path.is_file() or digest(path) != entry["sha256"]:
            raise ValueError(f"Source missing or checksum mismatch: {name}")
    return entries


def fetch_sources(root, lock, workers=4):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    entries = source_lock(lock)

    def fetch(pair):
        name, entry = pair
        path = root / name
        if path.is_file() and digest(path) == entry["sha256"]:
            return name
        last_error = None
        for url in entry["urls"]:
            for attempt in range(2):
                temp_path = None
                try:
                    with NamedTemporaryFile(dir=root, prefix=f".{name}.", delete=False) as file:
                        temp_path = Path(file.name)
                        request = Request(url, headers={"User-Agent": "SpliceGraph/1.0 research"})
                        hasher = hashlib.sha256()
                        bytes_read = 0
                        member = entry.get("archive_member")
                        limit = entry.get("max_archive_bytes", entry["size"])
                        with urlopen(request, timeout=90) as response:
                            while block := response.read(1024 * 1024):
                                bytes_read += len(block)
                                if bytes_read > limit:
                                    raise ValueError("File exceeds the locked size")
                                hasher.update(block)
                                file.write(block)
                    if member:
                        with zipfile.ZipFile(temp_path) as archive:
                            if archive.getinfo(member).file_size != entry["size"]:
                                raise ValueError("Archive member does not match its locked size")
                            payload = archive.read(member)
                        temp_path.write_bytes(payload)
                        bytes_read = len(payload)
                        hasher = hashlib.sha256(payload)
                    if bytes_read != entry["size"] or hasher.hexdigest() != entry["sha256"]:
                        raise ValueError("File does not match the locked release")
                    temp_path.replace(path)
                    return name
                except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
                    last_error = error
                    if attempt == 0:
                        time.sleep(0.7)
                finally:
                    if temp_path is not None:
                        temp_path.unlink(missing_ok=True)
        raise RuntimeError(f"Could not acquire verified input {name}: {last_error}")

    with ThreadPoolExecutor(max_workers=workers) as executor:
        return list(executor.map(fetch, entries.items()))
