"""Transactional cache for origin-validated GRIB byte ranges."""

from contextlib import closing
from hashlib import sha256
import json
import logging
import os
from pathlib import Path
import sqlite3
from time import time_ns


LOG = logging.getLogger(__name__)
MAX_ENTRY_BYTES = 64 * 1024**2


class RangeCache:
    def __init__(self, folder, max_bytes):
        self.path = Path(folder) / "grib-ranges-v1.sqlite3"
        self.max_bytes = max_bytes
        self.path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with closing(self.connect()) as db, db:
            db.execute("PRAGMA auto_vacuum=FULL")
            db.execute("""CREATE TABLE IF NOT EXISTS ranges (
                key TEXT PRIMARY KEY, body BLOB NOT NULL, checksum TEXT NOT NULL,
                size INTEGER NOT NULL, used INTEGER NOT NULL
            )""")
            db.execute("CREATE INDEX IF NOT EXISTS range_age ON ranges(used, key)")
            self.evict(db)

    def connect(self):
        return sqlite3.connect(self.path, timeout=10)

    @staticmethod
    def key(url, revision, start, end):
        if not (revision.etag or revision.version):
            return None
        identity = json.dumps([url, revision.size, revision.etag, revision.version, start, end])
        return sha256(identity.encode()).hexdigest()

    def supports(self, key, length):
        return key is not None and 0 < length <= min(self.max_bytes, MAX_ENTRY_BYTES)

    def read(self, key, length, destination):
        with closing(self.connect()) as db, db:
            record = db.execute("SELECT body, checksum FROM ranges WHERE key=?", (key,)).fetchone()
            if record is None:
                return "miss"
            body, checksum = record
            if len(body) != length or body[:4] != b"GRIB" or sha256(body).hexdigest() != checksum:
                db.execute("DELETE FROM ranges WHERE key=? AND checksum=?", (key, checksum))
                return "corrupt"
            db.execute("UPDATE ranges SET used=? WHERE key=?", (time_ns(), key))
        destination.write_bytes(body)
        return "hit"

    def write(self, key, path):
        body = path.read_bytes()
        with closing(self.connect()) as db, db:
            db.execute("INSERT OR REPLACE INTO ranges VALUES (?, ?, ?, ?, ?)",
                       (key, body, sha256(body).hexdigest(), len(body), time_ns()))
            self.evict(db)

    def evict(self, db):
        used = db.execute("SELECT COALESCE(SUM(size), 0) FROM ranges").fetchone()[0]
        if used > self.max_bytes:
            # Use one ordered scan and evict the oldest prefix of the LRU order.
            excess = used - self.max_bytes
            keys = []
            for key, size in db.execute("SELECT key, size FROM ranges ORDER BY used, key"):
                keys.append((key,))
                excess -= size
                if excess <= 0:
                    break
            db.executemany("DELETE FROM ranges WHERE key=?", keys)


def configured_cache():
    folder = os.environ.get("WXANALYSIS_RANGE_CACHE_DIR")
    if not folder:
        return None
    size = int(os.environ.get("WXANALYSIS_RANGE_CACHE_MIB", "1024"))
    if not 1 <= size <= 65536:
        raise ValueError("WXANALYSIS_RANGE_CACHE_MIB must be 1–65536")
    try:
        return RangeCache(folder, size * 1024**2)
    except (OSError, sqlite3.Error):
        LOG.warning("GRIB range cache unavailable at %s, fetching from origin", folder, exc_info=True)
        return None
