"""Check all-column snapshots against direct reads, including far-side records."""
from hashlib import sha256
from pathlib import Path
import gzip
import io
import json
import sqlite3
import tempfile

from mirch.spef import index_spef, read_spef


def check(example, cases, invoke, rejects):
    source = (example/"pair.spef").read_text()
    triplets = source.replace("*3:D0 *3:D1 50", "*3:D0 *3:D1 0:50:70").replace(
        "*3:D1 *3:D0 50", "*3:D1 *3:D0 0:50:70").replace(
        "*4 I\n", "*4 I *L 1:2:3\n").replace("*5 I\n", "*5 I *L 5:6:7\n", 1)
    unknown = source.replace("2 *3:D1 *3:D0 50", "").replace(
        "*3:D0 *3:D1 50", "*3:D0 far:D 50")
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        for i, text in enumerate([*cases, unknown, triplets, (example/"path.spef").read_text()]):
            db = folder / f"test #{i} ?.spefi"
            summary = index_spef(io.StringIO(text), db)
            assert summary["text_sha256"] == sha256(text.encode()).hexdigest()
            if summary["triplets"]:
                rejects("--corner", lambda: read_spef(db))
            for corner in ("min", "typ", "max") if summary["triplets"] else (None,):
                ref = read_spef(io.StringIO(text), corner=corner)
                with read_spef(db, corner=corner) as indexed:
                    assert summary["mirrored_copies"] == indexed.mirrors == ref.mirrors
                    assert summary["net_count"] == len(indexed.nets) == len(ref.nets)
                    assert list(indexed.nets.items()) == list(ref.nets.items())
                    assert indexed.ports == ref.ports and indexed.headers == ref.headers
                    rejects("unknown net", lambda: indexed.extract("absent"))
                    for seed in indexed.nets:
                        assert indexed.neighbors(seed) == ref.neighbors(seed)
                        for hops in (0, 1, 2):
                            for mode in ("ground", "ports"):
                                kwargs = dict(hops=hops, boundary=mode)
                                expected = ref.extract(seed, **kwargs)
                                actual = indexed.extract(seed, **kwargs)
                                assert expected.manifest() == actual.manifest()
                                assert expected.subckt() == actual.subckt()
                    if text == triplets:
                        assert len(indexed.extract("lane[1]", hops=1).nets) == (1 if corner == "min" else 2)
                rejects("closed", lambda: indexed.extract(seed))

        path = folder / "pair.spef.gz"
        path.write_bytes(gzip.compress(source.encode()))
        db = folder / "pair.spefi"
        report = json.loads(invoke("spef", path, "--index", db, "--json"))
        assert report["net_count"] == 2 and report["mirrored_copies"] == 1
        rejects("already exists", lambda: index_spef(path, db))
        path.unlink()
        assert invoke("spef", db, "--list").splitlines() == ["lane[0]", "lane[1]"]
        info = json.loads(invoke("spef", db, "--net", "lane[1]", "--json"))
        assert info["text_sha256"] == report["text_sha256"] and info["nets"][0]["coupling_f"] > 0
        assert invoke("spef", db, "--net", "lane[1]", "--hops", "1", "--stitch", "wire") == (
            invoke("spef", "-", "--stitch", "wire", text=source))
        # Damage a payload, leaving unrelated data readable.
        conn = sqlite3.connect(db)
        conn.execute("UPDATE records SET payload=x'00' WHERE name='lane[1]'")
        conn.commit()
        conn.close()
        with read_spef(db) as bad:
            assert bad.nets["lane[0]"].name == "lane[0]"
            rejects("invalid SPEF index record", lambda: bad.extract("lane[0]", hops=1))
        db.write_bytes(b"not an index")
        rejects("cannot open", lambda: read_spef(db))

        bad = folder / "bad.spefi"
        for message, text in (
                ("duplicate *D_NET", source + "*D_NET *2 0\n*END\n"),
                ("belongs to both", source.replace("1 *5 *3:D1 1", "1 *3:D0 *3:D1 1")),
                ("conflicting", triplets.replace("0:50:70", "0:50:80", 1)),
                ("load differs", triplets.replace("1:2:3", "1:2:4", 1)),
                ("matching *P", source.replace("*P *5 I", "")),
                ("declaring net", source.replace("*3:D0 *3:D1 50", "far *3:D1 50")),
                ("missing *END", source.rstrip()[:-4])):
            rejects(message, lambda: index_spef(io.StringIO(text), bad))
            rejects(message, lambda: read_spef(io.StringIO(text), corner="typ"))
            assert not bad.exists()
        response = json.loads(invoke("spef", "-", "--index", bad, "--json", text=text, code=1))
        assert response["error"]["code"] == "E_SPEF" and not bad.exists()
