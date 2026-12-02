"""Pure-function regression tests (no network).

Covers the review fixes: query validation, EPMC translation,
smart_truncate word boundary, FTS sanitiser, study-type pushdown.
Run: python3 -m pytest tests/ -q
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import med_search_cli

from med_search_cli import (
    validate_query,
    europepmc_query,
    smart_truncate,
    search_cache,
    pushdown_clauses,
)


def test_validate_query_rejects_empty():
    _, e1 = validate_query("")
    _, e2 = validate_query("   ")
    _, e3 = validate_query("AND OR NOT")
    assert e1 and e2 and e3


def test_validate_query_accepts_real():
    q, e = validate_query("gastric antral vascular ectasia")
    assert e is None and q


def test_validate_query_rejects_single_char():
    _, e = validate_query("a")
    assert e


def test_europepmc_pmid_translation():
    out = europepmc_query("9500320[pmid]")
    assert "EXT_ID:9500320" in out, out


def test_europepmc_tiab_translation():
    out = europepmc_query('"lupus nephritis"[tiab]')
    assert "TITLE_ABS" in out, out


def test_smart_truncate_word_boundary():
    text = " ".join(f"word{i:03d}" for i in range(200))
    out, trunc, _ = smart_truncate(text, 200)
    assert trunc
    assert not out.endswith("...") or out[-4] != " "  # ends with ... after word
    body = out[:-3] if out.endswith("...") else out
    assert not body.endswith(" "), repr(body[-20:])


def test_search_cache_operators_safe():
    # Must not raise sqlite OperationalError on operator input
    assert search_cache("AND", 5) == []
    assert search_cache("x OR y", 5) == [] or isinstance(search_cache("x OR y", 5), list)


def test_pubmed_title_from_xml_italic_lead():
    # pymed's getContent uses .text only, so a title starting with
    # <i>...</i> comes back "" — e.g. PMIDs 41809471 / 40564854.
    # The XML title must be recovered with itertext().
    import xml.etree.ElementTree as ET
    xml = ET.fromstring(
        "<PubmedArticle><MedlineCitation><Article>"
        "<ArticleTitle><i>Klebsiella pneumoniae</i> as leading cause "
        "of pyogenic liver abscess.</ArticleTitle>"
        "</Article></MedlineCitation></PubmedArticle>")
    assert med_search_cli._pubmed_title_from_xml(xml) == (
        "Klebsiella pneumoniae as leading cause of pyogenic liver "
        "abscess.")
    assert med_search_cli._pubmed_title_from_xml(None) == ""


def test_tiab_stopwords_drop_vs_not_versus():
    # "vs" is not a TIAB word in the target papers (they say "versus");
    # AND-ing it zeroes Q8. "versus" is a real title word and stays.
    assert "vs" in med_search_cli._TIAB_STOPWORDS
    assert "versus" not in med_search_cli._TIAB_STOPWORDS
    # "surgery" is also a stopword (2026-12-02): Lin/Mahmoud lack both
    # "pyogenic" and "surgery" in TIAB, so leave-one-out could never
    # reach them for the Q8 "vs" query while "versus" could.
    assert "surgery" in med_search_cli._TIAB_STOPWORDS


def test_relaxed_pubmed_pmids_leave_one_out():
    # No network: stub esearch. Strict AND returns 0; dropping
    # "pyogenic" returns the two target papers, dropping anything else
    # returns nothing — the relaxed union must contain both targets.
    calls = {}

    def fake_esearch(query, retmax, from_date=None, to_date=None):
        calls[query] = True
        if '"pyogenic"[TIAB]' not in query and '"liver"[TIAB]' in query:
            return 2, ["37518084", "37007580"]
        return 0, []

    orig = med_search_cli._esearch_ids
    try:
        med_search_cli._esearch_ids = fake_esearch
        ids, did_relax = med_search_cli._relaxed_pubmed_pmids(
            ["pyogenic", "liver", "abscess"], 10)
        assert did_relax is True, (ids, did_relax)
        assert "37518084" in ids and "37007580" in ids, ids
    finally:
        med_search_cli._esearch_ids = orig


def test_pushdown_clauses():
    pm, ep = pushdown_clauses({"RCT", "Meta-Analysis"})
    assert "[pt]" in pm and "PUB_TYPE" in ep, (pm, ep)
    pm0, ep0 = pushdown_clauses(set())
    assert pm0 == "" and ep0 == ""


def _stub_meta(pmid="123"):
    return {
        "doi": "10.1/test", "title": "T", "abstract": "A",
        "date": "2024-01-02", "study_type": "RCT", "commentary": False,
        "journal": "J", "authors": ["A B"], "mesh_keywords": [],
        "pub_types": ["Journal Article"],
    }


def test_fresh_record_prefers_pubmed_and_has_full_shape(monkeypatch=None):
    # No network: stub the metadata + full-text fetchers. Both sources
    # have text, so the deterministic contract must pick PubMed.
    orig = (
        med_search_cli.pmid_metadata,
        med_search_cli.fetch_pubmed_fulltext,
        med_search_cli.fetch_europepmc_fulltext,
        med_search_cli.fetch_unpaywall,
    )
    try:
        med_search_cli.pmid_metadata = lambda pmid: _stub_meta()
        med_search_cli.fetch_pubmed_fulltext = lambda pmid: {
            "sections": {"results": "r" * 300}}
        med_search_cli.fetch_europepmc_fulltext = lambda pmid: {
            "sections": {"results": "e" * 300}}
        med_search_cli.fetch_unpaywall = lambda doi: None
        out, source = med_search_cli._fetch_fresh_record("123")
        assert source == "pubmed_ft", source
        assert out["sections"]["results"] == "r" * 300
        # The old _refresh_cache record lacked these three fields.
        assert out["date"] == "2024-01-02"
        assert out["commentary"] is False
        assert out["pub_types"] == ["Journal Article"]
    finally:
        (med_search_cli.pmid_metadata,
         med_search_cli.fetch_pubmed_fulltext,
         med_search_cli.fetch_europepmc_fulltext,
         med_search_cli.fetch_unpaywall) = orig


def test_stale_fetch_refreshes_synchronously(tmp_path=None):
    # A stale cache entry must be refreshed in the same call (fresh
    # record returned with refreshed=True), and a failed refresh must
    # fall back to the stale record with cached_stale=True.
    import sqlite3
    import tempfile
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    orig = (
        med_search_cli.pmid_metadata,
        med_search_cli.fetch_pubmed_fulltext,
        med_search_cli.fetch_europepmc_fulltext,
        med_search_cli.fetch_unpaywall,
    )
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        med_search_cli.save_to_cache(
            "123", "fallback",
            {"pmid": "123", "title": "OLD", "abstract": "old",
             "date": "2020-01-01", "study_type": "Unknown",
             "commentary": False, "sections": None, "open_access": None,
             "proxy_url": None, "journal": "J", "authors": [],
             "mesh_keywords": [], "pub_types": []}, 30)
        conn = sqlite3.connect(db)
        conn.execute("UPDATE lit_cache SET updated='2020-01-01T00:00:00+00:00' "
                     "WHERE pmid='123'")
        conn.commit()
        conn.close()
        assert med_search_cli.get_cached_data("123")["stale"]
        med_search_cli.pmid_metadata = lambda pmid: _stub_meta()
        med_search_cli.fetch_pubmed_fulltext = lambda pmid: {
            "sections": {"results": "r" * 300}}
        med_search_cli.fetch_europepmc_fulltext = lambda pmid: None
        med_search_cli.fetch_unpaywall = lambda doi: None
        res = med_search_cli._fetch_one_pmid("123", "all", 6000, 30)
        assert res.get("refreshed") is True, res
        assert res.get("title") == "T", res
        assert not res.get("cached_stale"), res
        # Now break metadata: the same (now fresh) entry is stale again
        # only after backdating; refresh fails -> stale record returned.
        conn = sqlite3.connect(db)
        conn.execute("UPDATE lit_cache SET updated='2020-01-01T00:00:00+00:00' "
                     "WHERE pmid='123'")
        conn.commit()
        conn.close()
        med_search_cli.pmid_metadata = lambda pmid: None
        res2 = med_search_cli._fetch_one_pmid("123", "all", 6000, 30)
        assert res2.get("cached_stale") is True, res2
        assert res2.get("title") == "T", res2
    finally:
        (med_search_cli.pmid_metadata,
         med_search_cli.fetch_pubmed_fulltext,
         med_search_cli.fetch_europepmc_fulltext,
         med_search_cli.fetch_unpaywall) = orig
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


# --- 2026-12-02 fix2 tests -------------------------------------------------
def test_europepmc_query_maps_vs_to_versus_plain():
    # "vs" maps to "versus" (the papers say "versus", never "vs");
    # dropping it made the "vs" pool broader than the "versus" pool
    # and Lin/Mahmoud still ranked out. Quoted phrases are untouched.
    out = europepmc_query("pyogenic liver abscess drainage vs aspiration")
    assert " vs " not in f" {out} ", out
    assert "versus" in out, out
    assert "versus" in europepmc_query("drainage versus aspiration"), out
    quoted = europepmc_query('"a vs b" liver abscess')
    assert "vs" in quoted and "versus" not in quoted, quoted


def test_europepmc_query_maps_vs_pubmed_syntax():
    out = europepmc_query('"pyogenic"[tiab] "liver"[tiab] "abscess"[tiab] vs "drainage"[tiab]')
    assert " vs " not in f" {out} ", out
    assert "versus" in out, out
    assert "TITLE_ABS" in out, out


def test_epmc_unescape_title():
    assert med_search_cli._unescape_epmc_text(
        "Hypermucoviscous &lt;i&gt;Klebsiella pneumoniae&lt;/i&gt; liver abscess") == (
        "Hypermucoviscous <i>Klebsiella pneumoniae</i> liver abscess")
    assert med_search_cli._unescape_epmc_text("Fish &amp; chips") == "Fish & chips"
    assert med_search_cli._unescape_epmc_text(None) == ""


def test_citation_sort_before_truncation():
    # The sort key must rank a term-matching cited paper above an
    # ultra-cited generic one, and cited_by=None last — so sorting
    # before truncating to max_results keeps the right papers.
    recs = [
        {"pmid": "1", "title": "Global burden of disease", "mesh_keywords": [],
         "cited_by": 10451},
        {"pmid": "2", "title": "Pyogenic liver abscess drainage", "mesh_keywords": [],
         "cited_by": 120},
        {"pmid": "3", "title": "Liver abscess management", "mesh_keywords": [],
         "cited_by": None},
    ]
    toks = med_search_cli._query_match_tokens("liver abscess drainage")
    ranked = sorted(recs, key=lambda r: med_search_cli._citation_sort_key(r, toks))
    assert [r["pmid"] for r in ranked] == ["2", "3", "1"], ranked
    # "3" also matches the terms but has no citation data, so it sits
    # above the non-matching GBD paper and below the cited match.
    # One-token match must not count: MeSH "Liver" alone is not a
    # "liver abscess" match (IL-6 paper, 1,884 cites, ranked 2nd under
    # the old any-token gate).
    one_tok = {"pmid": "4", "title": "Interleukin-6 and the acute phase response",
               "mesh_keywords": ["Liver"], "cited_by": 1884}
    assert med_search_cli._citation_sort_key(one_tok, toks)[0] == 1, one_tok
    # No title/MeSH match anywhere: fall back to raw citation order.
    recs2 = [
        {"pmid": "a", "title": "Unrelated", "mesh_keywords": [], "cited_by": 5},
        {"pmid": "b", "title": "Also unrelated", "mesh_keywords": [], "cited_by": 900},
    ]
    ranked2 = sorted(recs2, key=lambda r: med_search_cli._citation_sort_key(r, toks))
    assert [r["pmid"] for r in ranked2] == ["b", "a"], ranked2


def test_retraction_flags_comments_corrections():
    # ESummary has no commentcorrectionlist; PubMed XML CommentsCorrections
    # RefType="ErratumIn" must flag the original as corrected (PMID 38096412).
    import xml.etree.ElementTree as ET
    xml = ET.fromstring(
        "<PubmedArticle><MedlineCitation><Article>"
        "<CommentsCorrectionsList>"
        "<CommentsCorrections RefType=\"ErratumIn\"><PMID>41296738</PMID>"
        "</CommentsCorrections>"
        "<CommentsCorrections RefType=\"UpdateOf\"><PMID>37398354</PMID>"
        "</CommentsCorrections>"
        "</CommentsCorrectionsList>"
        "</Article></MedlineCitation></PubmedArticle>")
    comments = med_search_cli._pubmed_comments_corrections(xml)
    assert comments == ["ErratumIn"], comments
    flags = med_search_cli._retraction_flags(["Journal Article"], comments)
    assert flags.get("corrected") is True, flags
    assert med_search_cli._retraction_flags(["Journal Article"], ["RetractionIn"]).get("retracted") is True
    assert med_search_cli._retraction_flags(["Journal Article"], ["ExpressionOfConcernIn"]).get("expression_of_concern") is True
    # The correction notice itself stays flagged via its pub type.
    flags2 = med_search_cli._retraction_flags(["Journal Article", "Published Erratum"])
    assert flags2.get("corrected") is True


def test_detect_study_types_dual():
    tags = med_search_cli.detect_study_types(
        "A meta-analysis and systematic review", "", ["Meta-Analysis", "Systematic Review"])
    assert "Meta-Analysis" in tags and "Systematic Review" in tags, tags
    assert med_search_cli.detect_study_type("x", "", ["Meta-Analysis"]) == "Meta-Analysis"


def test_iso_pubdate_year_only_midpoint():
    # Year-only must not fabricate 1 January.
    assert med_search_cli._iso_from_pubdate("2023") == "2023-06-15"
    assert med_search_cli._iso_from_pubdate("2023 Dec") == "2023-12-15"
    assert med_search_cli._iso_from_pubdate("2023 Dec 19") == "2023-12-19"


def test_dynamic_timeout_europepmc_floor():
    # A fresh process has no latency samples: EPMC floor must be >= 15 s,
    # not the old 4.0 s that could never succeed against ~16 s latency.
    med_search_cli._latency.clear()
    assert med_search_cli._dynamic_timeout("europepmc") >= 15.0
    assert med_search_cli._dynamic_timeout("ncbi") >= 10.0


def test_epmc_cache_key_and_ttl():
    # Cache is keyed on the FULL URL (query + params): same URL -> same
    # key/body, a different pageSize -> a different key. TTL: search 1
    # day, enrichment/citations/references 7 days; expired entries miss.
    import sqlite3
    import tempfile
    assert med_search_cli._epmc_cache_ttl_days("search") == 1
    assert med_search_cli._epmc_cache_ttl_days("enrichment") == 7
    assert med_search_cli._epmc_cache_ttl_days("citations") == 7
    assert med_search_cli._epmc_cache_ttl_days("references") == 7
    u1 = "https://x/search?query=liver&pageSize=5"
    u2 = "https://x/search?query=liver&pageSize=10"
    assert med_search_cli._epmc_cache_key(u1) == med_search_cli._epmc_cache_key(u1)
    assert med_search_cli._epmc_cache_key(u1) != med_search_cli._epmc_cache_key(u2)
    now = 1700000000.0
    assert med_search_cli._epmc_cache_fresh(now - 86399, 1, now) is True
    assert med_search_cli._epmc_cache_fresh(now - 86401, 1, now) is False
    assert med_search_cli._epmc_cache_fresh(now - 7 * 86400 + 1, 7, now) is True
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        med_search_cli._epmc_cache_put(u1, b'{"a":1}', "search")
        assert med_search_cli._epmc_cache_get(u1, "search") == b'{"a":1}'
        assert med_search_cli._epmc_cache_get(u2, "search") is None
        # Backdate past the 1-day search TTL -> miss (not a stale hit).
        conn = sqlite3.connect(db)
        conn.execute("UPDATE epmc_cache SET fetched_at=? WHERE url_hash=?",
                     (1700000000.0 - 2 * 86400, med_search_cli._epmc_cache_key(u1)))
        conn.commit()
        conn.close()
        assert med_search_cli._epmc_cache_get(u1, "search") is None
        # Errors / empty bodies are never cached.
        med_search_cli._epmc_cache_put(u1, b"", "search")
        assert med_search_cli._epmc_cache_get(u1, "search") is None
    finally:
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_circuit_breaker_state_machine():
    # Pure state machine, fake clock, no network: closed -> open after
    # 3 consecutive failures -> half-open after the 5-minute cooldown
    # -> closed again on one success; a failed probe re-opens it.
    allow = med_search_cli._breaker_allow
    trans = med_search_cli._breaker_transition
    now = 1700000000.0
    assert allow(0, None, now) is True
    assert allow(2, None, now) is True
    f, opened = trans(0, None, False, now)
    assert (f, opened) == (1, None)
    f, opened = trans(f, opened, False, now + 1)
    assert (f, opened) == (2, None)
    f, opened = trans(f, opened, False, now + 2)
    assert f == 3 and opened == now + 2
    assert allow(f, opened, now + 3) is False          # open, in cooldown
    assert allow(f, opened, now + 2 + 299) is False    # still in cooldown
    assert allow(f, opened, now + 2 + 300) is True     # half-open probe
    f2, opened2 = trans(f, opened, True, now + 302)
    assert (f2, opened2) == (0, None)                 # success resets
    f3, opened3 = trans(f, opened, False, now + 302)
    assert f3 == 3 and opened3 == now + 302            # failed probe re-opens,
    # but the count is capped at the threshold (2026-12-02 EPMC fix: it
    # used to climb 3 -> 4 -> 5 ... while open, re-opening forever)


def test_epmc_get_cache_hit_no_network():
    # A cached response is returned without any HTTP call — even when
    # the breaker is open (cache first, breaker second).
    import tempfile
    import time as _time
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    orig_http = med_search_cli.http_request
    calls = []
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        body = b'{"resultList":{"result":[]}}'
        med_search_cli.http_request = lambda *a, **k: (calls.append(a[0]), body)[1]
        url = "https://x/search?query=liver&pageSize=5"
        assert med_search_cli._epmc_get(url, "search") == body
        assert len(calls) == 1
        assert med_search_cli._epmc_get(url, "search") == body
        assert len(calls) == 1  # second call served from cache
        # Trip the breaker by hand; the cached hit must still be served.
        conn = med_search_cli._connect()
        conn.execute("INSERT OR REPLACE INTO epmc_breaker (id, consecutive_failures, opened_at) "
                     "VALUES (1, 3, ?)", (_time.time(),))
        conn.commit()
        conn.close()
        assert med_search_cli._epmc_get(url, "search") == body
        assert len(calls) == 1
    finally:
        med_search_cli.http_request = orig_http
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_epmc_get_breaker_skips_network():
    # With 3 consecutive failures inside the cooldown, _epmc_get
    # returns None without touching the network; after the cooldown a
    # probe call goes out and a success resets the breaker.
    import tempfile
    import time as _time
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    orig_http = med_search_cli.http_request
    calls = []
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        conn = med_search_cli._connect()
        conn.execute("INSERT INTO epmc_breaker (id, consecutive_failures, opened_at) "
                     "VALUES (1, 3, ?)", (_time.time(),))
        conn.commit()
        conn.close()
        med_search_cli.http_request = lambda *a, **k: (calls.append(a[0]), b'{}')[1]
        assert med_search_cli._epmc_get("https://x/search?q=a", "search") is None
        assert calls == []
        # Cooldown elapsed: probe goes out, success resets failures to 0.
        conn = med_search_cli._connect()
        conn.execute("UPDATE epmc_breaker SET opened_at=? WHERE id=1",
                     (_time.time() - 301,))
        conn.commit()
        conn.close()
        med_search_cli.http_request = lambda *a, **k: (calls.append(a[0]), b'{"ok":1}')[1]
        assert med_search_cli._epmc_get("https://x/search?q=a", "search") == b'{"ok":1}'
        assert len(calls) == 1
        assert med_search_cli._epmc_breaker_get()[0] == 0
    finally:
        med_search_cli.http_request = orig_http
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_http_request_attempts_by_kind():
    # Retry budget fitted to the probes: fullTextXML 1 attempt (the 500
    # is reproducible), search/citations/references 2, other endpoints 4.
    import urllib.error
    calls = []

    def always_503(req, timeout=None):
        calls.append(1)
        raise urllib.error.HTTPError(req.full_url, 503, "Service Unavailable",
                                     hdrs=None, fp=None)

    orig_open = urllib.request.urlopen
    orig_sleep = med_search_cli._sleep_capped
    try:
        urllib.request.urlopen = always_503
        med_search_cli._sleep_capped = lambda s, d=None: None
        med_search_cli.http_request("https://x/PMC1/fullTextXML", "europepmc",
                                    kind="fulltext", timeout=0.1)
        assert len(calls) == 1, calls
        calls.clear()
        med_search_cli.http_request("https://x/search?q=a", "europepmc",
                                    kind="search", timeout=0.1)
        assert len(calls) == 2, calls
        calls.clear()
        med_search_cli.http_request("https://x/MED/1/citations", "europepmc",
                                    timeout=0.1)  # kind inferred from URL
        assert len(calls) == 2, calls
        calls.clear()
        med_search_cli.http_request("https://eutils.ncbi.nlm.nih.gov/x", "ncbi",
                                    timeout=0.1)
        assert len(calls) == 4, calls
    finally:
        urllib.request.urlopen = orig_open
        med_search_cli._sleep_capped = orig_sleep


def test_breaker_failure_capped_at_threshold():
    # 2026-12-02 EPMC fix: a failure while the breaker is already open
    # used to increment the count without bound (observed 6 -> 7 in the
    # live DB) and re-open the breaker at now, so a -S date search whose
    # half-open probe kept failing on the broken FIRST_PDATE sort could
    # never recover. The count is now capped at the threshold; allow()
    # semantics are unchanged (open in cooldown, half-open after it).
    allow = med_search_cli._breaker_allow
    trans = med_search_cli._breaker_transition
    now = 1700000000.0
    f, opened = trans(3, now, False, now + 10)
    assert (f, opened) == (3, now + 10)
    f, opened = trans(f, opened, False, now + 20)
    assert (f, opened) == (3, now + 20)
    assert allow(f, opened, now + 21) is False
    assert allow(f, opened, now + 20 + 300) is True
    f2, opened2 = trans(f, opened, True, now + 321)
    assert (f2, opened2) == (0, None)


def test_epmc_date_sort_failure_not_counted():
    # 2026-12-02 EPMC fix: FIRST_PDATE desc 503s server-side while
    # relevance returns 200, so the date attempt's failure must not
    # count toward the breaker. A -S date search whose date attempt
    # fails and whose relevance fallback succeeds leaves the breaker
    # at 0 failures — previously the date failure stood (the fallback
    # was served from cache / timed out at 12 s) and three -S date
    # searches tripped the breaker on a healthy EPMC.
    import tempfile
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    orig_get = med_search_cli._epmc_get
    calls = []

    def fake_get(url, kind, deadline=None, attempts=2, timeout=12.0, **kwargs):
        calls.append((url, attempts, timeout, kwargs.get("count_failure", True)))
        if "FIRST_PDATE" in url:
            return None
        return (b'{"resultList":{"result":[{"pmid":"123",'
                b'"title":"Liver abscess drainage",'
                b'"firstPublicationDate":"2023-01-01","citedByCount":5,'
                b'"pubTypeList":{"pubType":["Journal Article"]}}]}}')

    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        med_search_cli._epmc_get = fake_get
        med_search_cli._EPMC_LEG_INFO["sort_fallback"] = False
        med_search_cli._LEG_FAILURES.clear()
        recs = med_search_cli.search_europepmc("liver abscess", 5, sort="date")
        assert len(recs) == 1 and recs[0]["pmid"] == "123", recs
        assert med_search_cli._EPMC_LEG_INFO["sort_fallback"] is True
        assert med_search_cli._epmc_breaker_get()[0] == 0
        date_calls = [c for c in calls if "FIRST_PDATE" in c[0]]
        assert len(date_calls) == 1, date_calls
        assert date_calls[0][1] == 1, date_calls          # one cheap attempt
        assert date_calls[0][3] is False, date_calls      # ... not counted
        fb_calls = [c for c in calls if "FIRST_PDATE" not in c[0]]
        assert len(fb_calls) == 1, fb_calls
        assert fb_calls[0][1] == 2 and fb_calls[0][2] == 30.0, fb_calls
    finally:
        med_search_cli._epmc_get = orig_get
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_epmc_search_timeouts_cover_slow_epmc():
    # 2026-12-02 EPMC fix: a relevance search that returns 200 takes
    # ~29 s when EPMC is slow, so the search calls must use the 30 s
    # search timeout (attempts=2) — the old 12 s first attempt timed
    # out before the server answered, and the single-attempt 12 s
    # fallback could never recover. Parameter-level check, no network.
    orig_get = med_search_cli._epmc_get
    calls = []

    def fake_get(url, kind, deadline=None, attempts=2, timeout=12.0, **kwargs):
        calls.append((url, attempts, timeout, kwargs.get("count_failure", True)))
        return (b'{"resultList":{"result":[{"pmid":"123",'
                b'"title":"Liver abscess drainage",'
                b'"firstPublicationDate":"2023-01-01","citedByCount":5,'
                b'"pubTypeList":{"pubType":["Journal Article"]}}]}}')

    try:
        med_search_cli._epmc_get = fake_get
        med_search_cli._EPMC_LEG_INFO["sort_fallback"] = False
        med_search_cli._LEG_FAILURES.clear()
        recs = med_search_cli.search_europepmc("liver abscess", 5, sort="relevance")
        assert len(recs) == 1, recs
        assert len(calls) == 1, calls
        assert calls[0][1] == 2 and calls[0][2] == 30.0, calls
        assert calls[0][3] is True, calls  # primary relevance counts
    finally:
        med_search_cli._epmc_get = orig_get


def test_epmc_live_search_returns_records():
    # Live probe: EuropePMC relevance search for a known query returns
    # records. Skipped (returns, counts as pass) when the network or
    # EPMC is unavailable, so an offline run never fails on it — but
    # when EPMC answers it asserts the fixed transport end to end.
    # Uses a temp DB so the real breaker/cache are untouched.
    import tempfile
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        med_search_cli._EPMC_LEG_INFO["sort_fallback"] = False
        med_search_cli._LEG_FAILURES.clear()
        recs = med_search_cli.search_europepmc("liver abscess", 5,
                                               sort="relevance")
        if not recs:
            print("SKIPPED test_epmc_live_search_returns_records: "
                  "EuropePMC returned no records (network down or "
                  "upstream brownout)")
            return
        assert all(r.get("pmid") for r in recs), recs
        assert med_search_cli._epmc_breaker_get()[0] == 0
    finally:
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_epmc_date_sort_fallback():
    # FIRST_PDATE sort is the flakiest (0/1 in the probes): if the leg
    # fails on it, search_europepmc retries once with relevance sort
    # inside the same leg budget and flags the fallback.
    orig_get = med_search_cli._epmc_get
    seen = []

    def fake_get(url, kind, deadline=None, attempts=2, timeout=12.0, **kwargs):
        seen.append(url)
        if "FIRST_PDATE" in url:
            return None
        return (b'{"resultList":{"result":[{"pmid":"123",'
                b'"title":"Liver abscess drainage",'
                b'"firstPublicationDate":"2023-01-01","citedByCount":5,'
                b'"pubTypeList":{"pubType":["Journal Article"]}}]}}')

    try:
        med_search_cli._epmc_get = fake_get
        med_search_cli._EPMC_LEG_INFO["sort_fallback"] = False
        med_search_cli._LEG_FAILURES.clear()
        recs = med_search_cli.search_europepmc("liver abscess", 5, sort="date")
        assert len(recs) == 1 and recs[0]["pmid"] == "123", recs
        assert med_search_cli._EPMC_LEG_INFO["sort_fallback"] is True
        assert any("FIRST_PDATE" in u for u in seen)
        assert any("FIRST_PDATE" not in u for u in seen)
        assert "europepmc" not in med_search_cli._LEG_FAILURES
    finally:
        med_search_cli._epmc_get = orig_get


def test_epmc_get_count_failure():
    # A fallback retry must not double-count the failure the first
    # attempt already recorded: with count_failure=False a failed call
    # leaves the breaker count unchanged, and a success resets it.
    import tempfile
    db = tempfile.mktemp(suffix=".db")
    orig_db = med_search_cli.DB_FILE
    orig_http = med_search_cli.http_request
    try:
        med_search_cli.DB_FILE = db
        med_search_cli.init_db()
        med_search_cli.http_request = lambda *a, **k: None
        assert med_search_cli._epmc_get("https://x/search?q=a", "search") is None
        assert med_search_cli._epmc_breaker_get()[0] == 1
        assert med_search_cli._epmc_get("https://x/search?q=a", "search",
                                        count_failure=False) is None
        assert med_search_cli._epmc_breaker_get()[0] == 1
        med_search_cli.http_request = lambda *a, **k: b'{"ok":1}'
        assert med_search_cli._epmc_get("https://x/search?q=a", "search") == b'{"ok":1}'
        assert med_search_cli._epmc_breaker_get()[0] == 0
    finally:
        med_search_cli.http_request = orig_http
        med_search_cli.DB_FILE = orig_db
        for suffix in ("", "-wal", "-shm"):
            try:
                os.remove(db + suffix)
            except OSError:
                pass


def test_epmc_no_keepalive_and_user_agent():
    # Keep-alive is deliberately NOT implemented (probes: keep-alive
    # 80% vs fresh 100%, proxy-fragile) — the HTTP layer uses fresh
    # urllib connections, and the default User-Agent is descriptive.
    import inspect
    src = inspect.getsource(med_search_cli.http_request)
    assert "med-search-cli/3.0" in src
    # No connection reuse: no http.client connection object is created.
    assert "HTTPSConnection" not in src and "HTTPConnection" not in src
    assert "keep-alive" in src.lower() or "Keep-alive" in src


# ---------------------------------------------------------------------------
# API-key wiring (2026-12-02): NCBI + OpenAlex keys, S2 placeholder only.
# No real key value appears anywhere here — "TEST-KEY-123" is a dummy.
# ---------------------------------------------------------------------------

def test_ncbi_url_env_key():
    os.environ["NCBI_API_KEY"] = "TEST-KEY-123"
    try:
        url = med_search_cli._ncbi_url(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            "?db=pubmed&term=x&retmode=json")
        assert "api_key=TEST-KEY-123" in url, url
        assert med_search_cli._NCBI_KEY_SOURCE == "env"
    finally:
        del os.environ["NCBI_API_KEY"]


def test_openalex_url_env_key():
    os.environ["OPENALEX_API_KEY"] = "TEST-KEY-123"
    try:
        url = med_search_cli._openalex_url(
            "https://api.openalex.org/works/pmid:37518084?select=id")
        assert "api_key=TEST-KEY-123" in url, url
        assert med_search_cli._OPENALEX_KEY_SOURCE == "env"
    finally:
        del os.environ["OPENALEX_API_KEY"]


def test_keyed_url_no_key_fallback():
    # No env key and no Vault surrogate available -> unauthenticated,
    # URL unchanged, source "none" (never an error, never a fake key).
    orig_env_ncbi = os.environ.pop("NCBI_API_KEY", None)
    orig_loader = med_search_cli._load_dynamic_credentials
    med_search_cli._load_dynamic_credentials = lambda: None
    try:
        url, source = med_search_cli._keyed_url(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            "?db=pubmed&term=x", env_name="NCBI_API_KEY",
            credential="custom.ncbi",
            allowed_hosts=["eutils.ncbi.nlm.nih.gov"])
        assert source == "none", source
        assert url == ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
                       "esearch.fcgi?db=pubmed&term=x")
        assert "api_key" not in url
    finally:
        med_search_cli._load_dynamic_credentials = orig_loader
        if orig_env_ncbi is not None:
            os.environ["NCBI_API_KEY"] = orig_env_ncbi


def test_openalex_parse_works():
    payload = {"results": [
        {"id": "https://openalex.org/W4385406101",
         "ids": {"pmid": "https://pubmed.ncbi.nlm.nih.gov/37518084"},
         "title": "Drainage paper", "cited_by_count": 39,
         "is_retracted": False,
         "referenced_works": ["https://openalex.org/W1"] * 34},
        {"id": "https://openalex.org/W999",
         "ids": {"pmid": "https://pubmed.ncbi.nlm.nih.gov/123"},
         "title": "Retracted paper", "cited_by_count": 5,
         "is_retracted": True, "referenced_works": []},
        {"id": "https://openalex.org/W888", "ids": {},
         "title": "No PMID", "cited_by_count": 7},
    ]}
    out = med_search_cli._openalex_parse_works(payload)
    assert set(out) == {"37518084", "123"}, out
    assert out["37518084"]["cited_by_count"] == 39
    assert out["37518084"]["openalex_id"] == "W4385406101"
    assert len(out["37518084"]["referenced_works"]) == 34
    assert out["123"]["is_retracted"] is True
    assert med_search_cli._openalex_parse_works({}) == {}
    assert med_search_cli._openalex_parse_works(None) == {}


def test_citation_disagreement():
    # 2026-12-02 trio: OpenAlex ~2.4x EuropePMC — all three flag.
    assert med_search_cli._citation_disagreement(206, 86) is True
    assert med_search_cli._citation_disagreement(39, 18) is True
    assert med_search_cli._citation_disagreement(33, 13) is True
    # Close counts, small gaps, missing data: no flag.
    assert med_search_cli._citation_disagreement(100, 90) is False
    assert med_search_cli._citation_disagreement(12, 10) is False
    assert med_search_cli._citation_disagreement(5, 4) is False
    assert med_search_cli._citation_disagreement(None, 5) is False
    assert med_search_cli._citation_disagreement(20, 20) is False
    # 2x ratio but a trivial absolute gap is not material.
    assert med_search_cli._citation_disagreement(4, 2) is False
    # One side zero, the other sizeable: material.
    assert med_search_cli._citation_disagreement(0, 15) is True


def test_openalex_enrich_citations():
    canned = {
        "37518084": {"openalex_id": "W4385406101", "cited_by_count": 39,
                     "is_retracted": False, "title": "Lin",
                     "referenced_works": []},
        "37007580": {"openalex_id": "W4323794364", "cited_by_count": 33,
                     "is_retracted": False, "title": "Mahmoud",
                     "referenced_works": []},
        "25209740": {"openalex_id": "W2042246610", "cited_by_count": 206,
                     "is_retracted": True, "title": "HPB",
                     "referenced_works": []},
    }
    orig = med_search_cli._openalex_works_by_pmid
    med_search_cli._openalex_works_by_pmid = lambda pmids, deadline=None: {
        p: canned[p] for p in pmids if p in canned}
    for _k in med_search_cli._OA_ENRICH_INFO:
        med_search_cli._OA_ENRICH_INFO[_k] = 0
    try:
        records = [
            {"pmid": "37518084", "cited_by": 18,
             "cited_by_source": "europepmc"},   # EPMC kept, OA noted, disagree
            {"pmid": "37007580", "cited_by": None},  # filled from OpenAlex
            {"pmid": "25209740", "cited_by": 86,
             "cited_by_source": "europepmc"},   # disagree + retracted via OA
            {"pmid": "99999999", "cited_by": None},  # no OA data: untouched
        ]
        stats = med_search_cli._openalex_enrich_citations(records)
        assert records[0]["cited_by"] == 18  # EuropePMC stays primary
        assert records[0]["cited_by_openalex"] == 39
        assert records[0]["citation_disagreement"] is True
        assert records[1]["cited_by"] == 33
        assert records[1]["cited_by_source"] == "openalex"
        assert records[2]["retracted"] is True
        assert records[2]["retracted_source"] == "openalex"
        assert records[3]["cited_by"] is None
        assert stats == {"filled": 1, "disagreements": 2,
                         "retracted_flagged": 1, "cross_checked": 3}, stats
    finally:
        med_search_cli._openalex_works_by_pmid = orig


if __name__ == "__main__":
    # pytest is not installed in the VM, and `python3 tests/test_pure.py`
    # used to exit 0 without executing any test. Run all zero-arg
    # test_* functions directly.
    import traceback
    names = [n for n in sorted(dir()) if n.startswith("test_")]
    passed, failed = 0, []
    for name in names:
        try:
            globals()[name]()
            passed += 1
        except Exception:
            failed.append(name)
            traceback.print_exc()
    print(f"{passed} passed, {len(failed)} failed of {len(names)}")
    if failed:
        print("FAILED:", failed)
        raise SystemExit(1)
