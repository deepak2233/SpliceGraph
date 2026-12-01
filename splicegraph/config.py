"""Deployment configuration and identities scoped to a research workspace."""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from secrets import compare_digest

DEFAULT_RELEASE = "sg-20261202-sequence-2"
LABEL = re.compile(r"[A-Za-z0-9._-]{3,80}")
HEX = re.compile(r"[0-9a-f]{64}")


@dataclass(frozen=True)
class Principal:
    workspace: str
    operator: bool = False


@dataclass(frozen=True)
class Settings:
    database_url: str = "sqlite:///./var/jobs.sqlite3"
    release_root: Path = Path("data/releases")
    trust_key: Path = Path("data/release-public.pem")
    active_release: str = DEFAULT_RELEASE
    mode: str = "demo"
    keys_path: Path | None = None
    max_variants: int = 1000
    max_body: int = 600_000
    demo_job_quota: int = 15
    lab_job_quota: int = 100
    lease_seconds: int = 45

    def __post_init__(self):
        if self.mode not in ("demo", "lab", "hosted"):
            raise ValueError("SPLICEGRAPH_MODE must be demo, lab, or hosted")
        if self.mode == "lab" and (
            not self.database_url.startswith(("postgresql://", "postgres://")) or not self.keys_path
        ):
            raise ValueError("Lab mode requires PostgreSQL and a mounted API-key file")
        if not 1 <= self.max_variants <= 4000 or not 65536 <= self.max_body <= 5_000_000:
            raise ValueError("Configure API size limits inside their supported range")
        if not 5 <= self.lease_seconds <= 300:
            raise ValueError("Lease must range from 5 to 300 seconds")
        if self.demo_job_quota < 1 or self.lab_job_quota < 1:
            raise ValueError("Workspace daily quotas must be positive")

    @classmethod
    def from_env(cls):
        values = os.environ
        key_file = values.get("SPLICEGRAPH_API_KEYS_FILE")
        return cls(
            database_url=values.get("SPLICEGRAPH_DB_URL", cls.database_url),
            release_root=Path(values.get("SPLICEGRAPH_RELEASE_ROOT", cls.release_root)),
            trust_key=Path(values.get("SPLICEGRAPH_TRUST_KEY", cls.trust_key)),
            active_release=values.get("SPLICEGRAPH_ACTIVE_RELEASE", cls.active_release),
            mode=values.get("SPLICEGRAPH_MODE", cls.mode),
            keys_path=Path(key_file) if key_file else None,
            max_variants=int(values.get("SPLICEGRAPH_MAX_VARIANTS", cls.max_variants)),
            max_body=int(values.get("SPLICEGRAPH_MAX_BODY", cls.max_body)),
            demo_job_quota=int(values.get("SPLICEGRAPH_DEMO_DAILY_JOBS", cls.demo_job_quota)),
            lab_job_quota=int(values.get("SPLICEGRAPH_LAB_DAILY_JOBS", cls.lab_job_quota)),
            lease_seconds=int(values.get("SPLICEGRAPH_LEASE_SECONDS", cls.lease_seconds)),
        )


class Keys:
    def __init__(self, path):
        self.principals = {}
        if path is not None:
            document = json.loads(path.read_text())
            for digest, item in document.items():
                if HEX.fullmatch(digest) is None or LABEL.fullmatch(item["workspace"]) is None:
                    raise ValueError("API keys require SHA-256 hex digests and valid workspace IDs")
                if item["role"] not in ("researcher", "operator"):
                    raise ValueError("Invalid workspace role")
                self.principals[digest] = Principal(item["workspace"], item["role"] == "operator")
            if not self.principals:
                raise ValueError("Configure at least one workspace API key")

    def authenticate(self, token):
        if not isinstance(token, str) or not 24 <= len(token) <= 256:
            return None
        supplied = sha256(token.encode()).hexdigest()
        for digest, principal in self.principals.items():
            if compare_digest(digest, supplied):
                return principal
        return None
