"""Protein features (domains, signal peptides, TM helices, disorder) from InterPro.

Two online sources, both run by EMBL-EBI:

1. InterPro Matches API (fast, no account): precomputed InterProScan results for
   every sequence in UniParc, looked up by the protein's MD5 checksum. Only the
   checksum leaves the computer.
       POST https://www.ebi.ac.uk/interpro/matches/api/matches  {"md5": [...<=100]}
2. InterProScan 5 job service (slow, 1-5 min/protein, needs an email address by
   EBI's terms): for sequences not in UniParc. The protein sequence is sent.
       https://www.ebi.ac.uk/Tools/services/rest/iprscan5/{run,status,result}

Results are cached per protein MD5 in ~/Library/breseqy/interpro_cache/, so a
protein is only looked up once. Nothing is sent unless the user opts in.
"""
from __future__ import annotations

import hashlib
import json
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable

from breseqy import __version__

MATCHES_URL = "https://www.ebi.ac.uk/interpro/matches/api/matches"
IPRSCAN_URL = "https://www.ebi.ac.uk/Tools/services/rest/iprscan5"
IPRSCAN_APPL = ["PfamA", "SMART", "CDD", "Phobius", "SignalP", "Coils", "MobiDBLite"]
CACHE_DIR = Path.home() / "Library" / "breseqy" / "interpro_cache"
USER_AGENT = f"breseqy/{__version__} (desktop app for breseq results)"
MAX_JOBS = 25           # EBI fair use: no more than 30 jobs in flight
POLL_SECONDS = 15
CACHE_VERSION = 2

DOMAIN_LIBS = {"Pfam", "SMART", "CDD", "PROSITE profiles", "NCBIfam", "HAMAP"}
DOMAIN_TYPES = {"Domain", "Repeat"}


@dataclass
class ProteinFeature:
    kind: str            # domain | repeat | signal | tm | disorder | coil | site
    start: int           # residues, 1-based inclusive
    end: int
    name: str            # short label for drawing
    description: str = ""
    source: str = ""     # Pfam, Phobius, SignalP, TMbed, GenBank, ...
    accession: str = ""  # member-database accession, e.g. PF00001
    entry: str = ""      # InterPro entry, e.g. IPR000276

    def overlaps(self, a: int, b: int) -> bool:
        return self.start <= b and self.end >= a


@dataclass
class ProteinAnnotation:
    md5: str
    status: str                      # found | computed | not_found | pending | error | offline
    features: list[ProteinFeature] = field(default_factory=list)
    families: list[str] = field(default_factory=list)
    source: str = ""                 # "InterPro Matches API", "InterProScan job", "GenBank"
    retrieved: str = ""
    job_id: str = ""
    message: str = ""

    def to_json(self) -> dict:
        d = asdict(self)
        d["cache_version"] = CACHE_VERSION
        return d

    @classmethod
    def from_json(cls, d: dict) -> "ProteinAnnotation":
        feats = [ProteinFeature(**f) for f in d.get("features", [])]
        return cls(d["md5"], d["status"], feats, d.get("families", []), d.get("source", ""),
                   d.get("retrieved", ""), d.get("job_id", ""), d.get("message", ""))


def md5_of(protein: str) -> str:
    return hashlib.md5(protein.rstrip("*").upper().encode()).hexdigest().upper()


# ------------------------------------------------------------------ parsing
def parse_matches(matches: list[dict]) -> tuple[list[ProteinFeature], list[str]]:
    """InterProScan-style matches (Matches API or iprscan5 JSON) -> simplified tracks."""
    feats: list[ProteinFeature] = []
    families: list[str] = []
    signals: dict[str, list[tuple[int, int]]] = {}
    tms: dict[str, list[tuple[int, int]]] = {}
    for m in matches:
        sig = m.get("signature") or {}
        lib = m.get("source") or (sig.get("signatureLibraryRelease") or {}).get("library", "")
        lib = {"PFAM": "Pfam", "PROSITE_PROFILES": "PROSITE profiles", "MOBIDB_LITE": "MobiDBLite",
               "PHOBIUS": "Phobius", "SIGNALP": "SignalP", "COILS": "Coils", "SMART": "SMART",
               "CDD": "CDD", "SIGNALP_GRAM_NEGATIVE": "SignalP", "SIGNALP_GRAM_POSITIVE": "SignalP",
               "SIGNALP_EUK": "SignalP"}.get(lib, lib)
        acc = sig.get("accession", "") or ""
        entry = sig.get("entry") or {}
        locs = [(int(l["start"]), int(l["end"])) for l in m.get("locations", []) if "start" in l]
        etype = entry.get("type") or sig.get("type") or ""
        if lib == "InterPro-N":
            continue  # AI-extended boundaries duplicate other tracks
        if lib in ("PANTHER", "PIRSF") or etype == "Family":
            name = entry.get("name") or sig.get("description") or sig.get("name") or acc
            if name and name not in families:
                families.append(name.replace("_", " "))
            continue
        if lib == "SignalP" or acc.upper().startswith("SIGNAL") or acc == "Signal_peptide":
            if acc.upper() in ("SIGNAL_PEPTIDE", "SIGNAL_PEPTIDE_N_REGION") or lib in ("SignalP", "TMbed") \
                    or acc == "Signal_peptide":
                signals.setdefault(lib, []).extend(locs)
            continue
        if acc.upper() in ("TRANSMEMBRANE", "TMHELIX", "TM_HELIX") or (lib == "TMbed" and "helix" in acc.lower()):
            tms.setdefault(lib, []).extend(locs)
            continue
        if lib in ("Phobius", "TMbed"):
            continue  # cytoplasmic / non-cytoplasmic topology segments
        if lib == "MobiDBLite":
            feats += [ProteinFeature("disorder", a, b, "disordered", "intrinsically disordered region", lib, acc)
                      for a, b in locs]
            continue
        if lib == "Coils":
            feats += [ProteinFeature("coil", a, b, "coiled coil", "coiled-coil region", lib, acc) for a, b in locs]
            continue
        if lib in DOMAIN_LIBS and (etype in DOMAIN_TYPES or lib == "Pfam"):
            label = sig.get("name") or entry.get("name") or acc
            desc = entry.get("description") or sig.get("description") or ""
            kind = "repeat" if etype == "Repeat" else "domain"
            for a, b in locs:
                feats.append(ProteinFeature(kind, a, b, str(label).replace("_", " "), desc, lib, acc,
                                            entry.get("accession") or ""))
    # signal peptide: prefer SignalP, then TMbed, then the longest Phobius region from residue 1
    for lib in ("SignalP", "TMbed", "Phobius"):
        locs = signals.get(lib)
        if locs:
            a, b = 1, max(e for s, e in locs if s <= 2) if any(s <= 2 for s, _ in locs) else max(e for _, e in locs)
            feats.append(ProteinFeature("signal", a, b, "signal peptide", f"predicted by {lib}", lib))
            break
    for lib in ("TMbed", "Phobius"):
        if tms.get(lib):
            feats += [ProteinFeature("tm", a, b, "TM", f"transmembrane helix ({lib})", lib)
                      for a, b in sorted(set(tms[lib]))]
            break
    return _dedupe(feats), families


def _dedupe(feats: list[ProteinFeature]) -> list[ProteinFeature]:
    """Keep one box per InterPro entry region; Pfam wins over other libraries."""
    order = {"Pfam": 0, "SMART": 1, "CDD": 2, "PROSITE profiles": 3}
    out: list[ProteinFeature] = []
    for f in sorted(feats, key=lambda f: (order.get(f.source, 9), f.start)):
        if f.kind in ("domain", "repeat"):
            clash = next((g for g in out if g.kind in ("domain", "repeat") and
                          ((g.entry and g.entry == f.entry) or g.accession == f.accession
                           or _overlap_frac(f, g) > 0.6)), None)
            if clash:
                continue
        out.append(f)
    return sorted(out, key=lambda f: (f.start, f.end))


def _overlap_frac(a: ProteinFeature, b: ProteinFeature) -> float:
    ov = min(a.end, b.end) - max(a.start, b.start) + 1
    return max(0, ov) / max(1, min(a.end - a.start + 1, b.end - b.start + 1))


# ----------------------------------------------------------------- HTTP
def _ssl_context() -> ssl.SSLContext:
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def _http(url: str, data: bytes | None = None, headers: dict | None = None, timeout: float = 60) -> bytes:
    req = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT, **(headers or {})})
    with urllib.request.urlopen(req, timeout=timeout, context=_ssl_context()) as r:
        return r.read()


class InterProClient:
    def __init__(self, email: str = "", allow_jobs: bool = True, cache_dir: Path = CACHE_DIR,
                 http: Callable = _http, sleep: Callable = time.sleep):
        self.email = email.strip()
        self.allow_jobs = allow_jobs and bool(self.email)
        self.cache_dir = Path(cache_dir)
        self.http = http
        self.sleep = sleep

    # ---- cache
    def _cache_path(self, md5: str) -> Path:
        return self.cache_dir / f"{md5}.json"

    def cached(self, md5: str) -> ProteinAnnotation | None:
        p = self._cache_path(md5)
        if not p.exists():
            return None
        try:
            d = json.loads(p.read_text())
            if d.get("cache_version") != CACHE_VERSION:
                return None
            return ProteinAnnotation.from_json(d)
        except (OSError, ValueError, KeyError, TypeError):
            return None

    def _store(self, ann: ProteinAnnotation) -> None:
        if ann.status in ("found", "computed", "not_found"):
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            self._cache_path(ann.md5).write_text(json.dumps(ann.to_json()))

    # ---- Matches API
    def lookup(self, md5s: list[str]) -> dict[str, ProteinAnnotation]:
        out: dict[str, ProteinAnnotation] = {}
        now = time.strftime("%Y-%m-%d")
        for i in range(0, len(md5s), 100):
            chunk = md5s[i:i + 100]
            body = json.dumps({"md5": chunk}).encode()
            raw = json.loads(self.http(MATCHES_URL, body, {"Content-Type": "application/json"}))
            for r in raw.get("results", []):
                md5 = str(r.get("md5", "")).upper()
                if r.get("found") and r.get("matches") is not None:
                    feats, fams = parse_matches(r["matches"])
                    out[md5] = ProteinAnnotation(md5, "found", feats, fams, "InterPro Matches API", now)
                else:
                    out[md5] = ProteinAnnotation(md5, "not_found", source="InterPro Matches API", retrieved=now)
        return out

    # ---- InterProScan jobs
    def submit(self, seq: str, title: str) -> str:
        fields = [("email", self.email), ("title", title[:60]), ("sequence", f">{title}\n{seq}"),
                  ("goterms", "false"), ("pathways", "false"), ("stype", "p")]
        fields += [("appl", a) for a in IPRSCAN_APPL]
        return self.http(f"{IPRSCAN_URL}/run", urllib.parse.urlencode(fields).encode(),
                         {"Content-Type": "application/x-www-form-urlencoded"}).decode().strip()

    def status(self, job: str) -> str:
        return self.http(f"{IPRSCAN_URL}/status/{job}").decode().strip()

    def result(self, job: str) -> list[dict]:
        d = json.loads(self.http(f"{IPRSCAN_URL}/result/{job}/json"))
        res = d.get("results") or []
        return res[0].get("matches", []) if res else []

    # ---- everything
    def annotate(self, proteins: dict[str, str], progress: Callable | None = None,
                 max_wait: float = 600, online: bool = True) -> dict[str, ProteinAnnotation]:
        """proteins: label -> sequence. Returns label -> annotation (never raises for network errors)."""
        def say(msg, i=0, n=0):
            if progress:
                progress(msg, i, n)

        by_md5: dict[str, list[str]] = {}
        seqs: dict[str, str] = {}
        for label, seq in proteins.items():
            m = md5_of(seq)
            by_md5.setdefault(m, []).append(label)
            seqs[m] = seq.rstrip("*").upper()
        anns: dict[str, ProteinAnnotation] = {}
        for m in by_md5:
            c = self.cached(m)
            if c and not (c.status == "not_found" and self.allow_jobs):
                anns[m] = c
        todo = [m for m in by_md5 if m not in anns]
        if todo and online:
            say(f"Looking up {len(todo)} protein(s) in InterPro", 0, len(todo))
            try:
                for m, a in self.lookup(todo).items():
                    if m in by_md5:
                        anns[m] = a
                        self._store(a)
            except (urllib.error.URLError, OSError, ValueError) as exc:
                for m in todo:
                    anns[m] = ProteinAnnotation(m, "error", message=f"InterPro lookup failed: {exc}")
        missing = [m for m in by_md5 if anns.get(m) and anns[m].status == "not_found"]
        if missing and online and self.allow_jobs:
            self._run_jobs(missing, seqs, by_md5, anns, say, max_wait)
        for m in by_md5:
            if m not in anns:
                anns[m] = ProteinAnnotation(m, "offline", message="online lookup is turned off")
        return {label: anns[m] for m, labels in by_md5.items() for label in labels}

    def _run_jobs(self, md5s, seqs, by_md5, anns, say, max_wait) -> None:
        jobs: dict[str, str] = {}
        t0 = time.time()
        queue = list(md5s)
        done = 0
        while (queue or jobs) and time.time() - t0 < max_wait:
            while queue and len(jobs) < MAX_JOBS:
                m = queue.pop(0)
                try:
                    jobs[m] = self.submit(seqs[m], by_md5[m][0])
                except (urllib.error.URLError, OSError) as exc:
                    anns[m] = ProteinAnnotation(m, "error", message=f"InterProScan submission failed: {exc}")
            say(f"InterProScan: {done} of {len(md5s)} proteins analysed (each takes 1–5 minutes)", done, len(md5s))
            self.sleep(POLL_SECONDS)
            for m, job in list(jobs.items()):
                try:
                    st = self.status(job)
                except (urllib.error.URLError, OSError):
                    continue
                if st == "FINISHED":
                    feats, fams = parse_matches(self.result(job))
                    a = ProteinAnnotation(m, "computed", feats, fams, "InterProScan job", time.strftime("%Y-%m-%d"),
                                          job)
                    anns[m] = a
                    self._store(a)
                    del jobs[m]
                    done += 1
                elif st in ("ERROR", "FAILURE", "NOT_FOUND"):
                    anns[m] = ProteinAnnotation(m, "error", job_id=job, message=f"InterProScan job {st.lower()}")
                    del jobs[m]
                    done += 1
        for m, job in jobs.items():
            anns[m] = ProteinAnnotation(m, "pending", job_id=job,
                                        message="InterProScan is still running; rebuild the report later")
        for m in queue:
            anns[m] = ProteinAnnotation(m, "pending", message="not submitted before the time limit")


# Geobacter sulfurreducens PCA DnaA (GSU0000): a public protein InterPro has domains for, used to
# test the connection. Only its MD5 checksum is sent.
TEST_PROTEIN = (
    "MEEVWLQAQSNLAKVLTHQTFNTWIEPIKYLGSKKNVLLLEAPNQFVRDRVSESYLPMILESVQSLTDSQTKIELLIAKPKTEKPKQPAA"
    "SEVTAAEPEACSGPDHSTNLNPKYTFDTFVCGGSNQFAHAAAQSVANSPAGKYNPLFIYGGVGLGKTHLLNAIGNHVLSVNRKARICFYT"
    "SEKFMNELINCLRYQKMDQFRNKFRKMDILLIDDIQFIAGKERTQEEFFHTFNSLYESHKQIVVTSDKFPKDIPGLEERLRSRFEWGLIA"
    "DIQAPDTETKVAILRKKADADHISLPDDVALFLASSSTTNVRELEGMLIRLGAVSSLTGKNITLDMAREVLKDIIVDKSKEITVEMIQKF"
    "VAEHFSLKVADLKSDKRLKALVIPRQIAIFLCRDLTKSSYPEIGERFGGKDHSTIIHSVKKVEKLLSQDFELRNTVDTLRKGLLS"
)


def check_connection(timeout: float = 15, http: Callable = _http) -> tuple[bool, str]:
    """Look up the test protein at the InterPro Matches API, skipping the cache.

    Returns (ok, message). ok means InterPro answered and returned domains for the test protein.
    Never raises.
    """
    client = InterProClient(cache_dir=CACHE_DIR, http=lambda url, data=None, headers=None:
                            http(url, data, headers, timeout=timeout))
    md5 = md5_of(TEST_PROTEIN)
    try:
        ann = client.lookup([md5]).get(md5)
    except urllib.error.HTTPError as exc:
        return False, f"InterPro answered with an error (HTTP {exc.code}). The service may be down; try later."
    except (urllib.error.URLError, OSError, TimeoutError) as exc:
        reason = getattr(exc, "reason", exc)
        return False, f"Couldn't reach InterPro at EMBL-EBI ({reason}). Check the internet connection."
    except ValueError:
        return False, "InterPro sent an answer breseqy couldn't read. The service may be changing; try later."
    if ann is None or ann.status != "found" or not ann.features:
        return False, "InterPro answered but returned no domains for the test protein."
    names = ", ".join(sorted({f.name for f in ann.features})[:2])
    return True, f"InterPro is reachable (test protein: DnaA, {len(ann.features)} features, e.g. {names})."
