import json
from pathlib import Path

from breseqy.report.effects import GeneHit, ProteinChange
from breseqy.report.interpro import (IPRSCAN_URL, MATCHES_URL, InterProClient, ProteinFeature, md5_of,
                                     parse_matches)
from breseqy.report.proteins import domain_effect, features_from_notes, merged_features
from breseqy.report.reference import Feature

FIX = json.loads((Path(__file__).parent / "fixture_interpro_matches.json").read_text())


def test_parse_real_matches_api_response():
    feats, fams = parse_matches(FIX["results"][0]["matches"])
    kinds = [(f.kind, f.start, f.end, f.source) for f in feats]
    assert ("signal", 1, 22, "SignalP") in kinds                 # SignalP preferred over Phobius/TMbed
    assert ("domain", 707, 770, "Pfam") in kinds
    assert ("repeat", 124, 145, "Pfam") in kinds
    assert not any(f.source == "InterPro-N" for f in feats)      # AI-extended duplicates dropped
    assert not any(f.source == "Phobius" and f.kind != "signal" for f in feats)  # topology segments dropped
    big = next(f for f in feats if f.start == 707)
    assert big.accession == "PF19077" and big.entry == "IPR044016"
    assert fams == ["Motility Chemotaxis Reg"]


class FakeHTTP:
    def __init__(self, found: set[str], job_result: list):
        self.found, self.job_result, self.calls, self.statuses = found, job_result, [], ["RUNNING", "FINISHED"]

    def __call__(self, url, data=None, headers=None, timeout=60):
        self.calls.append(url)
        if url == MATCHES_URL:
            md5s = json.loads(data)["md5"]
            return json.dumps({"results": [
                {"md5": m, "found": m in self.found, "matches": FIX["results"][0]["matches"] if m in self.found else None}
                for m in md5s]}).encode()
        if url == f"{IPRSCAN_URL}/run":
            assert b"email=me%40lab.edu" in data and b"appl=PfamA" in data
            return b"iprscan5-R20261124-000001-0001-1-p1m"
        if "/status/" in url:
            return self.statuses.pop(0).encode()
        if "/result/" in url:
            return json.dumps({"results": [{"matches": self.job_result}]}).encode()
        raise AssertionError(url)


def test_lookup_cache_and_jobs(tmp_path):
    known, novel = "MKTAYIAKQR", "MSSSSNEWWW"
    pfam = [m for m in FIX["results"][0]["matches"] if m["source"] == "Pfam"]
    http = FakeHTTP({md5_of(known)}, pfam)
    # without an email: unknown protein is reported, no job submitted
    c = InterProClient(cache_dir=tmp_path, http=http, sleep=lambda s: None)
    res = c.annotate({"geneA": known, "geneB": novel})
    assert res["geneA"].status == "found" and res["geneB"].status == "not_found"
    assert not any("/run" in u for u in http.calls)
    # second call is served from the cache: no network
    http.calls.clear()
    assert InterProClient(cache_dir=tmp_path, http=http).annotate({"geneA": known})["geneA"].status == "found"
    assert http.calls == []
    # with an email, the novel protein goes to InterProScan
    c2 = InterProClient(email="me@lab.edu", cache_dir=tmp_path, http=http, sleep=lambda s: None)
    res2 = c2.annotate({"geneB": novel})
    assert res2["geneB"].status == "computed"
    assert {f.source for f in res2["geneB"].features} == {"Pfam"}


def test_offline_never_touches_network(tmp_path):
    def boom(*a, **k):
        raise AssertionError("network used while offline")
    res = InterProClient(cache_dir=tmp_path, http=boom).annotate({"g": "MKV"}, online=False)
    assert res["g"].status == "offline"


def test_network_failure_is_reported_not_raised(tmp_path):
    import urllib.error

    def down(*a, **k):
        raise urllib.error.URLError("no route")
    res = InterProClient(cache_dir=tmp_path, http=down).annotate({"g": "MKV"})
    assert res["g"].status == "error" and "no route" in res["g"].message


def _hit(kind, **kw):
    f = Feature("chr", "CDS", 1, 1203, 1, locus_tag="X_1", name="xyzA")
    return GeneHit(f, "coding", protein=ProteinChange(kind, 400, **kw))


FEATS = [ProteinFeature("signal", 1, 22, "signal peptide", source="SignalP"),
         ProteinFeature("domain", 40, 150, "Kinase", "Protein kinase domain", "Pfam", "PF00069", "IPR000719"),
         ProteinFeature("tm", 200, 220, "TM", source="TMbed"),
         ProteinFeature("domain", 260, 380, "HATPase", "Histidine kinase domain", "Pfam", "PF02518", "IPR003594")]


def test_domain_effects():
    t = domain_effect(_hit("missense", new_len=400, aa_start=100, aa_end=100, label="G100D"), FEATS)
    assert "in the Protein kinase domain (Pfam PF00069, InterPro IPR000719, residues 40–150)" in t
    t = domain_effect(_hit("missense", new_len=400, aa_start=170, aa_end=170), FEATS)
    assert "between" in t and "outside any annotated domain" in t
    t = domain_effect(_hit("nonsense", new_len=210, aa_start=211, aa_end=400), FEATS)
    assert "keeps the signal peptide" in t and "Protein kinase domain" in t
    assert "cuts through 1 transmembrane helix" in t and "loses the Histidine kinase domain" in t
    t = domain_effect(_hit("deleted", new_len=0, aa_start=1, aa_end=400), FEATS)
    assert t.startswith("The missing protein would have contained") and "1 transmembrane helix" in t
    t = domain_effect(_hit("inframe_deletion", new_len=300, aa_start=30, aa_end=160), FEATS)
    assert "remove the Protein kinase domain" in t and "entirely" in t


def test_genbank_notes_win_for_signal_peptide():
    notes = [(1, 19, "signal peptide", "misc_feature"), (34, 426, "6-heme cytochrome", "misc_feature"),
             (60, 60, "lipid-modified cysteine", "misc_feature")]
    mine = features_from_notes(notes)
    assert [f.kind for f in mine] == ["signal", "domain", "site"]
    from breseqy.report.interpro import ProteinAnnotation
    ann = ProteinAnnotation("X", "found", [ProteinFeature("signal", 1, 25, "signal peptide", source="SignalP")])
    merged = merged_features(ann, notes)
    sig = [f for f in merged if f.kind == "signal"]
    assert len(sig) == 1 and sig[0].source == "your GenBank file"
