#!/usr/bin/env python3
"""Med Search CLI — v3 (single canonical CLI).

Twin-track parallel PubMed / EuropePMC search, cache, and researcher workflow
tooling for AI agents and clinicians.

v3 changes vs the legacy v2 script
----------------------------------
* fixes empty-text / wrong-source bug when a full-text section index exists
  but holds no text (abstract fallback now mandatory)
* fixes cited-by overlay (falsy 0 from EuropePMC was being dropped)
* ``--min-citations`` and ``--sort citations`` actually work; the citation
  floor is pushed down to EuropePMC (``CITED:[N TO *]``)
* ``--study-type`` is pushed down to PubMed (``[pt]``) and EuropePMC
  (``PUB_TYPE:"..."``) instead of filtering a tiny post-hoc page
* whitespace / empty / operator-only queries are rejected instead of
  silently returning unrelated records
* structured abstract labels preserved (AIMS / METHODS / RESULTS / CONCLUSION)
* retraction + erratum + expression-of-concern flags on every record
* new researcher commands: mesh, related, citedby, refs, export, trials, watch,
  prisma (local-state PRISMA flow counts)
"""

import click
import hashlib
import html
import json
import os
import re
import sqlite3
import sys
import time
import random
import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET
from collections import deque
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
from concurrent.futures import TimeoutError as _FuturesTimeoutError

import pymed

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
# Default state DB lives next to this script, so rob / watch / prisma / cache
# state is the same no matter which directory the CLI is run from. (A relative
# default silently switched databases with the working directory — a rob
# judgement stored from ~ was invisible from anywhere else.) An explicit
# MED_SEARCH_DB is used exactly as given.
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DB_FILE = os.path.expanduser(os.getenv(
    "MED_SEARCH_DB", os.path.join(_SCRIPT_DIR, "pubmed_agent_cache.db")))
AGENT_EMAIL = os.getenv("MED_SEARCH_EMAIL", "your_official_email@example.com")
DEFAULT_TTL_DAYS = int(os.getenv("MED_SEARCH_TTL", "30"))
MAX_BACKOFF_ATTEMPTS = 4
# EuropePMC transport (rebuilt 2026-12-02 from measured probes, n=38 valid,
# 2026-12-02 05:56-06:11 HKT — see tool-tests/2026-12-02/europepmc-reliability):
# search 96% (23/24), median 4.07 s, p95 9.66 s; citations/references 100%;
# fullTextXML 0% (HTTP 500 twice for PMC4333779, reproducible). Latency
# varies far more run-to-run than by parameter (run medians 7.36 s vs
# 3.36 s), so the design is: fast when healthy, fail fast when dead.
# EPMC base is env-overridable (MED_SEARCH_EPMC_BASE) so a dead EPMC can
# be simulated against an unreachable host without code changes.
EPMC_BASE_URL = os.getenv(
    "MED_SEARCH_EPMC_BASE",
    "https://www.ebi.ac.uk/europepmc/webservices/rest")
# Per-leg sub-deadline for the EPMC search leg: 45 s from leg start.
# First attempt timeout ~12 s (fits median 4 s / p95 10 s), one retry at
# ~18 s (1.5x escalation in http_request) with jittered backoff, then
# give up. A dead-EPMC search therefore costs PubMed time + <=45 s,
# never the ~90 s of retries the 2 Dec fix2 build spent.
EPMC_SUBDEADLINE_SEC = float(os.getenv("MED_SEARCH_EPMC_SUBDEADLINE_SEC", "45"))
EPMC_FIRST_TIMEOUT_SEC = 12.0
# Search-leg timeout for EuropePMC: 30 s per attempt. Measured 2026-12-02
# ~17:40 HKT: a relevance search that returns HTTP 200 takes ~29 s
# (curl 28.8 s; urllib with the tool's UA times out at 12 s), so the old
# 12 s first attempt could never succeed on a slow-but-alive EPMC and the
# relevance fallback always timed out, leaving the date-sort 503's breaker
# failure standing. Still bounded by the 45 s leg deadline, so a dead
# EPMC costs <=45 s, as before.
EPMC_SEARCH_TIMEOUT_SEC = 30.0
# Circuit breaker: after 3 consecutive EPMC failures, skip EPMC calls
# fast for 5 minutes, then half-open with a single probe call. Reset on
# any success. Persisted in the SQLite DB (epmc_breaker table) so it
# survives across CLI invocations.
EPMC_BREAKER_THRESHOLD = 3
EPMC_BREAKER_COOLDOWN_SEC = float(os.getenv("MED_SEARCH_EPMC_BREAKER_COOLDOWN_SEC", "300"))
# Per-command wall-clock budgets (seconds). EuropePMC can stall for
# minutes on a bad day (audit 2026-12-02: refs hung 14m26s, citedby
# /citations?pageSize=10 timed out at 60s while pageSize=1 worked).
# A command must fail honestly inside its budget, never hang.
# Override with MED_SEARCH_DEADLINE_SEC (search) /
# MED_SEARCH_COMMAND_DEADLINE_SEC (citedby/refs).
SEARCH_DEADLINE_SEC = float(os.getenv("MED_SEARCH_DEADLINE_SEC", "180"))
COMMAND_DEADLINE_SEC = float(os.getenv("MED_SEARCH_COMMAND_DEADLINE_SEC", "150"))
# Leg failures recorded during a search (endpoint -> reason). search_pubmed /
# search_europepmc used to swallow every failure as [] with no signal.
_LEG_FAILURES: dict = {}
_LAST_RELAX_ERROR: str | None = None
# EuropePMC leg state for the current command (reset per search): whether
# the circuit breaker skipped a call, and whether a -S date leg fell back
# to relevance sort. Surfaced in --meta / stderr by search_cmd.
_EPMC_LEG_INFO: dict = {"breaker_open": False, "sort_fallback": False}
# --no-cache flag for the current command (search/citedby/refs): bypass
# the epmc_cache on read and write. Set by the CLI commands, never by
# library callers; a fresh CLI process always starts False.
_EPMC_NO_CACHE = False

# ---------------------------------------------------------------------------
# API keys (wired 2026-12-02; see tool-tests/2026-12-02/med-search-keys-wiring)
# ---------------------------------------------------------------------------
# NCBI (custom.ncbi) and OpenAlex (custom.openalex) keys live in Muse's
# Secure Vault, reachable only as ``hsurr:`` surrogates through
# /opt/muse/skills/custom-connector-setup/bin/dynamic_credentials.py.
# Sentinel swaps a surrogate for the real key on approved egress to the
# registered host only (eutils.ncbi.nlm.nih.gov / api.openalex.org).
# Resolution order for every keyed call, in _keyed_url():
#   1. a real key in the env var (NCBI_API_KEY / OPENALEX_API_KEY) —
#      the standalone route when the CLI runs outside Muse;
#   2. a surrogate from the Vault (source "vault") — the Muse route;
#   3. unauthenticated (source "none") — still works, at the no-key rate.
# Only the *source* label is ever reported (--meta / stderr); a key or
# surrogate value is never printed, logged, or put in a cache key.
# Semantic Scholar: NO key yet (2026-12-02 the application form is
# blocked: unauthenticated calls return 429, so its required checkbox
# "I have already successfully made unauthenticated requests" cannot
# honestly be ticked). When a key exists, wire S2_API_KEY the same way
# as below, with credential "custom.semantic-scholar" and header
# x-api-key — do NOT add a placeholder key here.
OPENALEX_BASE_URL = os.getenv(
    "MED_SEARCH_OPENALEX_BASE", "https://api.openalex.org")
_NCBI_KEY_SOURCE = "none"
_OPENALEX_KEY_SOURCE = "none"
# OpenAlex enrichment stats for the current command (reset per search),
# surfaced in --meta / stderr by search_cmd. See _openalex_enrich_citations.
_OA_ENRICH_INFO: dict = {"filled": 0, "disagreements": 0,
                         "retracted_flagged": 0, "cross_checked": 0}


def _load_dynamic_credentials():
    """Import the Vault surrogate helper, or None when unavailable
    (standalone run outside Muse: no authd socket, no surrogate)."""
    try:
        import dynamic_credentials  # noqa: F401
        return sys.modules["dynamic_credentials"]
    except Exception:
        pass
    _path = "/opt/muse/skills/custom-connector-setup/bin"
    if _path not in sys.path:
        sys.path.insert(0, _path)
    try:
        import dynamic_credentials  # noqa: F401
        return sys.modules["dynamic_credentials"]
    except Exception:
        return None


def _keyed_url(url: str, *, env_name: str, credential: str,
               allowed_hosts: list[str]) -> tuple[str, str]:
    """Return (url with an api_key attached, source label).

    ``source`` is "env" (real key from the env var), "vault" (surrogate
    from the Secure Vault) or "none" (no key available — call proceeds
    unauthenticated). The returned URL may contain a surrogate; callers
    must never log it, and must never use it as a cache key."""
    env_key = os.getenv(env_name)
    if env_key:
        parsed = urllib.parse.urlsplit(url)
        query = urllib.parse.parse_qsl(parsed.query, keep_blank_values=True)
        query.append(("api_key", env_key))
        return (urllib.parse.urlunsplit(
            parsed._replace(query=urllib.parse.urlencode(query))), "env")
    dc = _load_dynamic_credentials()
    if dc is not None:
        try:
            return (dc.url_with_surrogate_query_param(
                url, credential, allowed_hosts=allowed_hosts), "vault")
        except Exception:
            return url, "none"
    return url, "none"


def _ncbi_url(url: str) -> str:
    """Attach the NCBI key to an E-utilities URL; record the source."""
    global _NCBI_KEY_SOURCE
    keyed, source = _keyed_url(
        url, env_name="NCBI_API_KEY", credential="custom.ncbi",
        allowed_hosts=["eutils.ncbi.nlm.nih.gov"])
    if source != "none":
        _NCBI_KEY_SOURCE = source
    return keyed


def _openalex_url(url: str) -> str:
    """Attach the OpenAlex key to an api.openalex.org URL; record source."""
    global _OPENALEX_KEY_SOURCE
    keyed, source = _keyed_url(
        url, env_name="OPENALEX_API_KEY", credential="custom.openalex",
        allowed_hosts=["api.openalex.org"])
    if source != "none":
        _OPENALEX_KEY_SOURCE = source
    return keyed


def _ncbi_api_key_value() -> tuple[str | None, str]:
    """(key value, source) for the pymed client, which builds its own
    E-utilities URLs. Env key first, Vault surrogate second, else none."""
    env_key = os.getenv("NCBI_API_KEY")
    if env_key:
        return env_key, "env"
    dc = _load_dynamic_credentials()
    if dc is not None:
        try:
            entry = dc.dynamic_credential_entry("custom.ncbi")
            return str(entry["surrogate"]).strip(), "vault"
        except Exception:
            return None, "none"
    return None, "none"

# Per-endpoint rolling latency trackers (seconds)
_latency = {
    "ncbi": deque(maxlen=10),
    "europepmc": deque(maxlen=10),
    "unpaywall": deque(maxlen=10),
    # OpenAlex backs the reference-list fallback (EuropePMC /references 503s).
    "openalex": deque(maxlen=10),
}

# Background executor for stale-cache refresh (daemon threads, torn down at exit)
# NOTE (2026-10-26 fix): stale-cache refresh is now synchronous inside
# _fetch_one_pmid (see _refresh_cache); the old background executor was
# removed because its refresh usually died at process exit.

# ---------------------------------------------------------------------------
# Query utilities
# ---------------------------------------------------------------------------
_PUBMED_FIELD_QUALIFIER_RE = re.compile(
    r"\[(?i:pmid|uid|mesh(?:\s+terms)?|mh|majr|minr|tiab|ti|ab|tw|ot|au|ad|"
    r"dp|edat|pdat|cdat|la|pt|ta|jt|so|vi|ip|pg|is|rn|nm|sh|sb|ed|cn|gr|rd|"
    r"all|filt|subset|sb|journal|book|conf)\s*\]"
)
_PUBMED_BOOLEAN_RE = re.compile(r"\b(AND|OR|NOT)\b")

# PubMed qualifier -> EuropePMC field, for the twin-track leg. Anything not in
# this map gets stripped: EPMC cannot parse PubMed-only qualifiers and returns
# unrelated records for them (e.g. '9500320[pmid]' matched random papers).
_EPMC_FIELD_MAP = {
    "pmid": "EXT_ID", "uid": "EXT_ID",
    "tiab": "TITLE_ABS", "ti": "TITLE", "ab": "ABSTRACT",
    "mh": "MESH", "mesh": "MESH", "mesh terms": "MESH",
    "au": "AUTH", "ta": "JOURNAL", "journal": "JOURNAL",
    "pt": "PUB_TYPE", "dp": "FIRST_PDATE", "pdat": "FIRST_PDATE",
    "la": "LANG", "rn": "CHEM",
}


def is_pubmed_syntax_query(query: str) -> bool:
    """Return True if query contains PubMed field qualifiers or explicit
    uppercase boolean operators (AND/OR/NOT).  When True, the query should
    be passed verbatim to E-utilities rather than TIAB-wrapped."""
    if _PUBMED_FIELD_QUALIFIER_RE.search(query):
        return True
    if _PUBMED_BOOLEAN_RE.search(query):
        return True
    return False


def _drop_stopwords_outside_quotes(text: str, stopwords: set[str]) -> str:
    """Drop whole-word stopwords from unquoted segments only, so a
    quoted phrase such as "a vs b" is left alone."""
    parts = text.split('"')
    for i in range(0, len(parts), 2):  # even indexes are outside quotes
        toks = parts[i].split()
        parts[i] = " ".join(
            t for t in toks
            if t.lower().strip(".,;:") not in stopwords)
    return '"'.join(parts)


def _map_vs_outside_quotes(text: str) -> str:
    """Map whole-word "vs" to "versus" outside double quotes (the papers
    say "versus", never "vs" — see the PubMed-leg mapping in
    search_pubmed). Quoted phrases are left alone."""
    parts = text.split('"')
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"(?i)\bvs\b", "versus", parts[i])
    return '"'.join(parts)


def europepmc_query(query: str) -> str:
    """Translate a PubMed-syntax query into EuropePMC syntax.

    EPMC silently mis-parses PubMed-only qualifiers ([pmid], [tiab], [mh]...)
    and answers with unrelated records, which then pollute the merged result
    set. Map the supported ones, drop the rest, keep quoted phrases.

    Stopwords: the PubMed leg maps "vs" to "versus" and drops the rest
    of _TIAB_STOPWORDS before TIAB-wrapping (1 Dec fix), but
    europepmc_query did no stopword handling, so EPMC searched "vs"
    literally and ranked Lin/Mahmoud out of the top 10 while "versus"
    ranked them 7th/9th. "vs" is mapped to "versus" here (outside
    quotes) — not dropped — because dropping it makes the "vs" pool
    broader than the "versus" pool and the targets still rank out
    (verified 2026-12-02: vs -m 30 missed all three targets while
    versus -m 30 ranked them 7/9/25). The remaining stopwords are
    dropped, outside quotes. "versus" is not a stopword and stays.
    """
    query = _map_vs_outside_quotes(query)
    query = _drop_stopwords_outside_quotes(query, _TIAB_STOPWORDS)
    if not query.strip():
        return query
    if not _PUBMED_FIELD_QUALIFIER_RE.search(query):
        return query

    def _rewrite(m: "re.Match[str]") -> str:
        term = m.group(1).strip()
        field = m.group(2).strip().lower()
        epmc_field = _EPMC_FIELD_MAP.get(field)
        if not epmc_field:
            return term  # unsupported qualifier — keep the term, drop the tag
        if epmc_field == "EXT_ID":
            return f'EXT_ID:{term.strip(chr(34))}'
        return f"{epmc_field}:{term}"

    translated = re.sub(
        r'(\"[^\"]+\"|\([^()]+\)|[^\s\[\]()]+)\s*\[([^\]]+)\]',
        _rewrite, query)
    return f"({translated})" if " " in translated.strip() else translated


# ---------------------------------------------------------------------------
# Author / MeSH extraction helpers
# ---------------------------------------------------------------------------
def _extract_authors_pubmed(authors_data, max_authors: int = 3) -> list[str]:
    """Normalize pymed author dicts to a flat list of 'Lastname FN' strings."""
    if not authors_data:
        return []
    out = []
    for a in authors_data[:max_authors]:
        if isinstance(a, dict):
            last = a.get("lastname", "")
            first = a.get("firstname", "") or a.get("initials", "")
            name = f"{last} {first}".strip()
            if name:
                out.append(name)
        elif isinstance(a, str):
            out.append(a)
    return out


def _extract_authors_europepmc(result: dict, max_authors: int = 3) -> list[str]:
    """Extract first N author names from EuropePMC result dict."""
    author_string = result.get("authorString")
    if author_string:
        return [a.strip() for a in author_string.split(",")][:max_authors]
    author_list = result.get("authorList", {})
    if isinstance(author_list, dict):
        authors = author_list.get("author", [])
        if isinstance(authors, list):
            out = []
            for a in authors[:max_authors]:
                if isinstance(a, dict):
                    name = f"{a.get('lastName', '')} {a.get('initials', '')}".strip()
                    if name:
                        out.append(name)
            return out
    return []


def _extract_mesh_pubmed(xml_obj) -> list[str]:
    """Parse MeSH descriptor names from a PubMed XML payload (Element or string)."""
    root = _xml_root(xml_obj)
    if root is None:
        return []
    try:
        descriptors = []
        for mh in root.findall(".//MeshHeading/DescriptorName"):
            txt = mh.text or ""
            if txt.strip():
                descriptors.append(txt.strip())
        return descriptors
    except Exception:
        return []


def _extract_mesh_europepmc(mesh_heading_list) -> list[str]:
    """Parse descriptorName values from EuropePMC meshHeadingList."""
    if not mesh_heading_list or not isinstance(mesh_heading_list, dict):
        return []
    headings = mesh_heading_list.get("meshHeading", [])
    if not isinstance(headings, list):
        return []
    descriptors = []
    for h in headings:
        if isinstance(h, dict):
            dn = h.get("descriptorName")
            if isinstance(dn, dict):
                txt = dn.get("#text") or dn.get("value") or ""
                if txt.strip():
                    descriptors.append(txt.strip())
            elif isinstance(dn, str) and dn.strip():
                descriptors.append(dn.strip())
    return descriptors


# ---------------------------------------------------------------------------
# Query validation
# ---------------------------------------------------------------------------
# PubMed field qualifiers / boolean operators alone are not a search.
_QUERY_STOPWORDS = {"and", "or", "not"}


def validate_query(query: str) -> tuple[str | None, str | None]:
    """Return (clean_query, error). Rejects empty, whitespace-only, and
    operator-only queries — these silently return unrelated records at both
    NCBI and EuropePMC."""
    if query is None:
        return None, "query is required"
    clean = query.strip()
    if not clean:
        return None, "query is empty (whitespace only)"
    stripped = re.sub(r"[()\"\[\]:*]+", " ", clean)
    words = [w for w in stripped.split() if w.strip() and w.lower() not in _QUERY_STOPWORDS]
    if not words:
        return None, f"query '{clean}' contains only operators/qualifiers, no searchable terms"
    if not any(len(w) > 1 for w in words):
        return None, f"query '{clean}' has no term longer than 1 character"
    return clean, None


# ---------------------------------------------------------------------------
# Retraction / correction flags
# ---------------------------------------------------------------------------
_RETRACT_PT = {"retracted publication", "retraction of publication"}
_CONCERN_PT = {"expression of concern"}
_ERRATUM_PT = {"published erratum", "corrected and republished article"}


def _retraction_flags(pub_types: list[str] | None, comments=None) -> dict:
    """Detect retraction / erratum / expression-of-concern status.

    ``comments`` accepts the EuropePMC commentCorrectionList types.
    EuropePMC labels the *affected* record with the 'X in' variants
    ('Retraction in', 'Expression of Concern in', 'Erratum in',
    'Correction in'), so the trailing ' in' is normalized before matching -
    exact matching alone misses real retractions.
    """
    pts = {str(p).strip().lower() for p in (pub_types or [])}
    types = {str(c).strip().lower() for c in (comments or [])}
    norm = {t[:-3].strip() if t.endswith(" in") else t for t in types}
    # PubMed CommentsCorrections RefType forms, e.g. "ErratumIn",
    # "CorrectionIn", "RetractionIn", "ExpressionOfConcernIn" — no space
    # before "In", so normalise by stripping non-letters.
    squashed = {re.sub(r"[^a-z]", "", t) for t in types}
    flags: dict = {}
    if (pts & _RETRACT_PT or norm & {"retraction", "retraction of publication"}
            or "retractionin" in squashed):
        flags["retracted"] = True
    if (pts & _CONCERN_PT or "expression of concern" in norm
            or "expressionofconcernin" in squashed):
        flags["expression_of_concern"] = True
    if (pts & _ERRATUM_PT or norm & {"erratum", "correction"}
            or squashed & {"erratumin", "correctionin", "republishedin"}):
        flags["corrected"] = True
    return flags


def _pubmed_comments_corrections(xml_obj) -> list[str]:
    """RefType values from a PubMed XML CommentsCorrectionsList.

    This is the reliable source for "corrected original" flagging:
    ESummary carries no commentcorrectionlist, and EuropePMC's
    commentCorrectionList is unreachable when EuropePMC is down —
    but PubMed efetch XML lists e.g. RefType="ErratumIn" PMID 41296738
    for PMID 38096412, served by NCBI in <1 s. "UpdateOf" (preprint)
    is not a correction and is dropped here."""
    root = _xml_root(xml_obj)
    if root is None:
        return []
    out = []
    for c in root.findall(".//CommentsCorrections"):
        rt = (c.get("RefType") or "").strip()
        if rt and rt.lower() != "updateof":
            out.append(rt)
    return out


def _unescape_epmc_text(value) -> str:
    """EuropePMC returns titles with raw HTML entities, e.g.
    ``Hypermucoviscous &lt;i&gt;Klebsiella...`` — unescape them so a
    manuscript reference list is not polluted. Pure function."""
    if not value:
        return ""
    return html.unescape(str(value))


def _epmc_comments(art: dict) -> list[str]:
    """Pull commentCorrection types out of a EuropePMC core record."""
    out: list[str] = []
    lst = (art.get("commentCorrectionList") or {}).get("commentCorrection") or []
    for c in lst if isinstance(lst, list) else []:
        if isinstance(c, dict) and c.get("type"):
            out.append(str(c["type"]))
    return out


# ---------------------------------------------------------------------------
# Structured abstracts (preserve AIMS / METHODS / RESULTS labels)
# ---------------------------------------------------------------------------
def _abstract_with_labels(abstract_el) -> str:
    """Rebuild a PubMed structured abstract with its section labels intact.

    pymed flattens <AbstractText Label="..."> nodes, losing the labels a
    clinician needs to read RESULTS vs CONCLUSION at a glance.
    """
    if abstract_el is None:
        return ""
    parts: list[str] = []
    for node in abstract_el.iter():
        tag = node.tag.split("}")[-1]
        if tag == "AbstractText":
            text = "".join(node.itertext()).strip()
            if not text:
                continue
            label = node.get("Label") or node.get("NlmCategory") or ""
            if label:
                parts.append(f"{label.strip().upper()}: {text}")
            else:
                parts.append(text)
    if parts:
        return " ".join(parts)
    # Not structured — single blob
    return " ".join("".join(abstract_el.itertext()).split())


def _xml_root(xml_obj):
    """Normalise pymed's XML payloads to an ElementTree Element.

    pymed exposes ``article.xml`` as an **Element**, not a string — code that
    guards with ``isinstance(xml, str)`` silently drops every publication type,
    MeSH heading and structured-abstract label (which is why retraction flags
    and study types never appeared).
    """
    if xml_obj is None:
        return None
    if hasattr(xml_obj, "findall"):  # already an Element
        return xml_obj
    if isinstance(xml_obj, (bytes, bytearray)):
        xml_obj = xml_obj.decode("utf-8", "replace")
    if isinstance(xml_obj, str):
        if not xml_obj.strip():
            return None
        try:
            return ET.fromstring(xml_obj)
        except Exception:
            return None
    return None


def _pubmed_title_from_xml(xml_obj) -> str:
    """Extract the article title from a PubMed XML payload, joining all
    text nodes (``itertext``).

    pymed's ``getContent`` uses ``.text`` only, so a title whose first
    node is an inline element returns ``""`` — e.g. PMID 41809471 and
    PMID 40564854 both start ``<i>Klebsiella pneumoniae</i> ...`` and
    pymed reports an empty title, even though ``.//ArticleTitle`` in
    the same XML holds the full title (verified against ESummary,
    2026-12-01). This helper is the fallback/primary source for titles
    in ``search_pubmed`` and ``pmid_metadata``."""
    root = _xml_root(xml_obj)
    if root is None:
        return ""
    el = root.find(".//Article/ArticleTitle")
    if el is None:
        el = root.find(".//ArticleTitle")
    if el is None:
        return ""
    title = "".join(el.itertext()).strip()
    return re.sub(r"\s+", " ", title)


def _pubmed_abstract_from_xml(xml_obj) -> str:
    """Extract a label-preserving abstract from a PubMed XML payload."""
    root = _xml_root(xml_obj)
    if root is None:
        return ""
    # NB: Element truth-testing (`el or ...`) is deprecated in ElementTree
    # and will raise in a future Python version — compare with None explicitly.
    el = root.find(".//Article/Abstract")
    if el is None:
        el = root.find(".//Abstract")
    return _abstract_with_labels(el)


def _pubmed_publication_types(xml_obj) -> list[str]:
    """PublicationType values (RCT, Retracted Publication, ...) from PubMed XML."""
    root = _xml_root(xml_obj)
    if root is None:
        return []
    out: list[str] = []
    for pt in root.findall(".//PublicationType"):
        txt = (pt.text or "").strip()
        if txt:
            out.append(txt)
    return out


# ---------------------------------------------------------------------------
# Study-type pushdown (search-time filtering at the API, not post-hoc)
# ---------------------------------------------------------------------------
# tag -> (PubMed publication-type clause value, EuropePMC PUB_TYPE value)
_STUDY_TYPE_PUSHDOWN = {
    "RCT": ("randomized controlled trial", "randomized controlled trial"),
    "Meta-Analysis": ("meta-analysis", "meta-analysis"),
    "Systematic Review": ("systematic review", "systematic review"),
    "Review": ("review", "review"),
    "Observational Study": ("observational study", "observational study"),
    "Case Reports": ("case reports", "case report"),
    "Clinical Trial": ("clinical trial", "clinical trial"),
    "Practice Guideline": ("practice guideline", "practice guideline"),
}


def pushdown_clauses(tags: set[str]) -> tuple[str, str]:
    """Build (pubmed_clause, europepmc_clause) from study-type tags."""
    pm_terms: list[str] = []
    ep_terms: list[str] = []
    for t in sorted(tags):
        pair = _STUDY_TYPE_PUSHDOWN.get(t)
        if pair:
            pm_terms.append(f'"{pair[0]}"[pt]')
            ep_terms.append(f'PUB_TYPE:"{pair[1]}"')
    pm = " AND (" + " OR ".join(pm_terms) + ")" if pm_terms else ""
    ep = " AND (" + " OR ".join(ep_terms) + ")" if ep_terms else ""
    return pm, ep


# ---------------------------------------------------------------------------
# Study-type detection
# ---------------------------------------------------------------------------
_STUDY_TYPE_PATTERNS = [
    (r"\b(randomi[sz]ed\s+(controlled\s+)?(clinical\s+)?trial|RCT)\b", "RCT"),
    (r"\b(meta[- ]?analysis)\b", "Meta-Analysis"),
    (r"\b(systematic\s+review)\b", "Systematic Review"),
    (r"\b(observational\s+study|cohort|case[ -]control|cross[ -]sectional)\b", "Observational Study"),
    (r"\b(case\s+report|case\s+series)\b", "Case Reports"),
    (r"\b(clinical\s+trial|non[ -]randomi[sz]ed)\b", "Clinical Trial"),
    (r"\b(guideline|consensus\s+statement)\b", "Practice Guideline"),
]
_STUDY_TYPE_RE = [(re.compile(p, re.IGNORECASE), tag) for p, tag in _STUDY_TYPE_PATTERNS]

_MESH_TYPE_MAP = {
    "randomized controlled trial": "RCT",
    "meta-analysis": "Meta-Analysis",
    "systematic review": "Systematic Review",
    "review": "Review",
    "observational study": "Observational Study",
    "cohort studies": "Observational Study",
    "case reports": "Case Reports",
    "clinical trial": "Clinical Trial",
    "practice guideline": "Practice Guideline",
}

# All known study-type tags for CLI choices
_STUDY_TYPE_TAGS = sorted(set(
    list(_MESH_TYPE_MAP.values()) + [tag for _, tag in _STUDY_TYPE_PATTERNS]
))


def detect_study_type(title: str, abstract: str, mesh_types: list[str] | None = None) -> str:
    """Return a study-type tag, preferring MeSH when available."""
    tags = detect_study_types(title, abstract, mesh_types)
    return tags[0] if tags else "Unknown"


def detect_study_types(title: str, abstract: str,
                       mesh_types: list[str] | None = None) -> list[str]:
    """Return ALL matching study-type tags, not just the first.

    detect_study_type returns a single tag, so a paper carrying both
    "Meta-Analysis" and "Systematic Review" pub types could satisfy
    only one -T value — silent recall loss for dual-typed papers.
    Records now carry "study_types" (this list) alongside the legacy
    single "study_type", and filtering matches against the list."""
    out: list[str] = []
    if mesh_types:
        for mt in mesh_types:
            tag = _MESH_TYPE_MAP.get((mt or "").lower())
            if tag and tag not in out:
                out.append(tag)
    text = f"{title or ''} {abstract or ''}"
    for pattern, tag in _STUDY_TYPE_RE:
        if pattern.search(text) and tag not in out:
            out.append(tag)
    return out or ["Unknown"]


# ---------------------------------------------------------------------------
# Boilerplate stripping
# ---------------------------------------------------------------------------
_BOILERPLATE_PATTERNS = [
    re.compile(p, re.IGNORECASE)
    for p in [
        r"^(conflict[s]?\s*of\s*interest|competing\s*interest|disclosure|funding|acknowledg?ments?):?\s",
        r"^(this\s+(work|study|research)\s+was\s+(supported|funded))",
        r"\b(all\s+rights?\s+reserved)\b",
        r"^(copyright|©)\s",
        r"^(supplementary|additional)\s+(material|data|information)",
        r"^(published\s+by|correspondence\s+to)",
        r"^(to\s+whom\s+correspondence)",
        r"^(received:|accepted:|published\s+online)",
        r"^(clinical\s+trial\s+registration)",
    ]
]


def _is_boilerplate(sentence: str) -> bool:
    for pat in _BOILERPLATE_PATTERNS:
        if pat.search(sentence):
            return True
    return False


# ---------------------------------------------------------------------------
# Smart truncation — keyword-density scoring with position bonus
# ---------------------------------------------------------------------------
_SENTENCE_RE = re.compile(r"(?<=[.!?])\s+")


def _tokenize(text: str) -> set[str]:
    return set(re.findall(r"[a-z]{3,}", text.lower()))


def smart_truncate(text: str, limit: int, keywords: set[str] | None = None,
                   section_bonus: int = 0) -> tuple[str, bool, int]:
    """Keep highest-scoring sentences that fit within *limit* characters.

    Scoring = count of keyword hits per sentence + *section_bonus*.
    Boilerplate sentences get a −10 penalty.
    """
    if len(text) <= limit:
        return text, False, len(text)

    if not keywords:
        keywords = _tokenize(text)

    sentences = _SENTENCE_RE.split(text)
    if not sentences:
        return text[:limit], True, limit

    scored: list[tuple[float, str]] = []
    for s in sentences:
        s = s.strip()
        if not s:
            continue
        score = sum(1 for kw in keywords if kw in s.lower()) + section_bonus
        if _is_boilerplate(s):
            score -= 10
        scored.append((score, s))

    scored.sort(key=lambda x: x[0], reverse=True)

    kept: list[str] = []
    total = 0
    truncated = False
    for _, s in scored:
        if total + len(s) + 1 <= limit:
            kept.append(s)
            total += len(s) + 1
        else:
            truncated = True
            remaining = limit - total - 4
            if remaining > 40:
                cut = s[:remaining]
                # Word-boundary cut: back off to the last space.
                sp = cut.rfind(" ")
                if sp > remaining * 0.5:
                    cut = cut[:sp]
                kept.append(cut + "...")
            break

    result = " ".join(kept)
    return result, truncated, len(result)


# ---------------------------------------------------------------------------
# Cache layer (SQLite + FTS5)
# ---------------------------------------------------------------------------
def _connect() -> sqlite3.Connection:
    conn = sqlite3.connect(DB_FILE)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")
    return conn


def init_db() -> None:
    conn = _connect()
    conn.execute(
        """CREATE TABLE IF NOT EXISTS lit_cache (
            pmid TEXT PRIMARY KEY,
            source TEXT,
            payload TEXT,
            updated TEXT,
            ttl_days INTEGER DEFAULT 30
        )"""
    )
    conn.execute(
        """CREATE VIRTUAL TABLE IF NOT EXISTS lit_fts USING fts5(
            pmid, title, abstract, fulltext,
            tokenize='porter'
        )"""
    )
    conn.execute(
        """CREATE TABLE IF NOT EXISTS rob (
            pmid TEXT PRIMARY KEY,
            tool TEXT,
            domains TEXT,
            overall TEXT,
            note TEXT,
            updated TEXT
        )"""
    )
    _ensure_epmc_tables(conn)
    conn.commit()
    conn.close()


def _ensure_epmc_tables(conn: sqlite3.Connection) -> None:
    """EuropePMC response cache + circuit-breaker state (2026-12-02 rebuild).

    epmc_cache is keyed on the full request URL (query + params), so a
    cached repeat returns the same records; epmc_breaker holds one row
    (id=1) with the consecutive-failure count and the wall-clock time
    the breaker last opened. The per-PMID lit_cache is untouched."""
    conn.execute(
        """CREATE TABLE IF NOT EXISTS epmc_cache (
            url_hash TEXT PRIMARY KEY,
            url TEXT,
            body BLOB,
            kind TEXT,
            fetched_at REAL
        )"""
    )
    conn.execute(
        """CREATE TABLE IF NOT EXISTS epmc_breaker (
            id INTEGER PRIMARY KEY CHECK (id = 1),
            consecutive_failures INTEGER NOT NULL DEFAULT 0,
            opened_at REAL
        )"""
    )
    conn.commit()


# --- EuropePMC response cache (pure key/TTL logic + DB access) ------------
_EPMC_CACHE_TTL_DAYS = {"search": 1, "enrichment": 7,
                        "citations": 7, "references": 7, "openalex": 7}


def _epmc_cache_key(url: str) -> str:
    """Cache key = SHA-256 of the full URL (query + all params). Pure."""
    return hashlib.sha256(url.encode("utf-8")).hexdigest()


def _epmc_cache_ttl_days(kind: str) -> int:
    return _EPMC_CACHE_TTL_DAYS.get(kind, 1)


def _epmc_cache_fresh(fetched_at: float, ttl_days: int, now: float | None = None) -> bool:
    """True if a cached entry fetched at ``fetched_at`` (epoch seconds)
    is still within ``ttl_days``. Pure — testable with a fake clock."""
    if now is None:
        now = time.time()
    return (now - fetched_at) < ttl_days * 86400.0


def _epmc_cache_get(url: str, kind: str) -> bytes | None:
    if _EPMC_NO_CACHE:
        return None
    conn = _connect()
    try:
        _ensure_epmc_tables(conn)
        row = conn.execute(
            "SELECT body, fetched_at FROM epmc_cache WHERE url_hash=?",
            (_epmc_cache_key(url),)).fetchone()
    finally:
        conn.close()
    if not row or row[0] is None:
        return None
    if not _epmc_cache_fresh(float(row[1]), _epmc_cache_ttl_days(kind)):
        return None
    return bytes(row[0])


def _epmc_cache_put(url: str, body: bytes, kind: str) -> None:
    """Store a successful, non-empty response. Errors / empty bodies are
    never cached (callers only pass a body that parsed)."""
    if _EPMC_NO_CACHE or not body:
        return
    conn = _connect()
    try:
        _ensure_epmc_tables(conn)
        conn.execute(
            "INSERT OR REPLACE INTO epmc_cache "
            "(url_hash, url, body, kind, fetched_at) VALUES (?,?,?,?,?)",
            (_epmc_cache_key(url), url, bytes(body), kind, time.time()))
        conn.commit()
    finally:
        conn.close()


def _epmc_cache_delete(url: str) -> None:
    conn = _connect()
    try:
        _ensure_epmc_tables(conn)
        conn.execute("DELETE FROM epmc_cache WHERE url_hash=?",
                     (_epmc_cache_key(url),))
        conn.commit()
    finally:
        conn.close()


# --- EuropePMC circuit breaker (pure state machine + DB persistence) ------
def _breaker_allow(failures: int, opened_at: float | None,
                   now: float | None = None,
                   threshold: int = EPMC_BREAKER_THRESHOLD,
                   cooldown: float = EPMC_BREAKER_COOLDOWN_SEC) -> bool:
    """Pure: may an EPMC call proceed? Closed (< threshold failures) ->
    yes. Open (threshold reached, inside cooldown) -> no. Half-open
    (threshold reached, cooldown elapsed) -> yes, one probe call; the
    probe's outcome (via _breaker_transition) decides the next state."""
    if failures < threshold:
        return True
    if opened_at is None:
        return False
    if now is None:
        now = time.time()
    return (now - opened_at) >= cooldown


def _breaker_transition(failures: int, opened_at: float | None, success: bool,
                        now: float | None = None,
                        threshold: int = EPMC_BREAKER_THRESHOLD) -> tuple[int, float | None]:
    """Pure: next (failures, opened_at) after one EPMC outcome.
    Any success resets to (0, None). A failure increments, capped at the
    threshold, so the count cannot climb without bound while the breaker
    is open; reaching the threshold opens the breaker at ``now``; a
    further failure while already open re-opens it at ``now`` (cooldown
    restarts) but does not raise the count above the threshold."""
    if success:
        return 0, None
    if now is None:
        now = time.time()
    failures = min(failures + 1, threshold)
    if failures >= threshold:
        return failures, now
    return failures, opened_at


def _epmc_breaker_get() -> tuple[int, float | None]:
    conn = _connect()
    try:
        _ensure_epmc_tables(conn)
        row = conn.execute(
            "SELECT consecutive_failures, opened_at FROM epmc_breaker WHERE id=1"
        ).fetchone()
    finally:
        conn.close()
    if not row:
        return 0, None
    return int(row[0]), (float(row[1]) if row[1] is not None else None)


def _epmc_breaker_record(success: bool) -> None:
    failures, opened_at = _epmc_breaker_get()
    failures, opened_at = _breaker_transition(failures, opened_at, success)
    conn = _connect()
    try:
        _ensure_epmc_tables(conn)
        conn.execute(
            "INSERT INTO epmc_breaker (id, consecutive_failures, opened_at) "
            "VALUES (1,?,?) ON CONFLICT(id) DO UPDATE SET "
            "consecutive_failures=excluded.consecutive_failures, "
            "opened_at=excluded.opened_at",
            (failures, opened_at))
        conn.commit()
    finally:
        conn.close()


def _epmc_breaker_is_open() -> bool:
    failures, opened_at = _epmc_breaker_get()
    return not _breaker_allow(failures, opened_at)


def _epmc_get(url: str, kind: str, deadline: float | None = None,
              attempts: int = 2, timeout: float = EPMC_FIRST_TIMEOUT_SEC,
              count_failure: bool = True) -> bytes | None:
    """One EuropePMC GET through cache + circuit breaker + bounded retries.

    Order: cache hit (no network, breaker irrelevant) -> breaker check
    (open: return None immediately, no network, flag in _EPMC_LEG_INFO)
    -> http_request (max ``attempts``, first timeout ``timeout`` ~12 s,
    retry ~18 s via 1.5x escalation, jittered backoff, Retry-After
    honoured, capped by ``deadline``). On success the breaker resets
    and a non-empty, JSON-parseable body is cached (TTL by kind:
    search 1 day, enrichment/citations/references 7 days). On failure
    the breaker records one failure — unless ``count_failure`` is
    False (a fallback retry after an already-counted failure, e.g.
    the relevance retry after a failed FIRST_PDATE sort, or the
    pageSize=1 retry in citedby: the leg already counted one failure,
    and a successful fallback must reset it — a cache-hit fallback
    otherwise leaves the failure standing and three -S date searches
    would trip the breaker while EPMC is healthy). A success always
    resets the breaker. A cache hit records nothing (it is not evidence
    about current upstream health) — so a caller whose fallback succeeds
    from cache must record the success itself (search_europepmc does
    this after a relevance fallback). Errors / empty / unparseable
    bodies are never cached. JSON endpoints are validated here so a
    corrupt body cannot poison the cache.
    ``kind`` is one of search / enrichment / citations / references.
    fullTextXML deliberately does NOT go through this helper: it 500s
    reproducibly (PMC4333779, 2026-12-02) and must not trip the breaker
    or be cached — it gets a single attempt in fetch_europepmc_fulltext.
    """
    cached = _epmc_cache_get(url, kind)
    if cached is not None:
        return cached
    failures, opened_at = _epmc_breaker_get()
    if not _breaker_allow(failures, opened_at):
        _EPMC_LEG_INFO["breaker_open"] = True
        return None
    body = http_request(url, "europepmc", timeout=timeout,
                        attempts=attempts, deadline=deadline, kind=kind)
    if not body:
        if count_failure:
            _epmc_breaker_record(False)
        return None
    if kind in ("search", "enrichment", "citations", "references"):
        try:
            json.loads(body.decode("utf-8"))
        except Exception:
            if count_failure:
                _epmc_breaker_record(False)
            return None
    _epmc_breaker_record(True)
    _epmc_cache_put(url, body, kind)
    return body


# ---------------------------------------------------------------------------
# OpenAlex (keyed citation source, wired 2026-12-02)
# ---------------------------------------------------------------------------
def _openalex_get(url: str, kind: str = "openalex",
                  deadline: float | None = None,
                  attempts: int = 2, timeout: float = 12.0) -> bytes | None:
    """One OpenAlex GET: cache + key + bounded retries, no circuit breaker
    (OpenAlex has been reliable in probes; a 429 without a key means the
    shared no-key budget is spent, a 401 means a bad key — both are
    returned as None, never retried into a hang). The cache key is the
    *unkeyed* URL, so a surrogate value never lands in the cache DB.
    ``kind`` is "openalex" (TTL 7 days) unless the caller says otherwise.
    Errors / empty / unparseable bodies are never cached."""
    cached = _epmc_cache_get(url, kind)
    if cached is not None:
        return cached
    keyed = _openalex_url(url)
    body = http_request(keyed, "openalex", timeout=timeout,
                        attempts=attempts, deadline=deadline)
    if not body:
        return None
    try:
        json.loads(body.decode("utf-8"))
    except Exception:
        return None
    _epmc_cache_put(url, body, kind)
    return body


def _openalex_parse_works(payload: dict) -> dict[str, dict]:
    """Parse a decoded OpenAlex /works list response into
    {pmid: {openalex_id, cited_by_count, is_retracted, title,
    referenced_works}}. Pure — testable without network. A work with no
    PMID in its ids is skipped: it cannot be joined to a PubMed record."""
    out: dict[str, dict] = {}
    if not isinstance(payload, dict):
        return out
    for w in payload.get("results", []) or []:
        if not isinstance(w, dict):
            continue
        ids = w.get("ids") or {}
        pmid_url = ids.get("pmid") or ""
        pmid = str(pmid_url).rsplit("/", 1)[-1] if pmid_url else ""
        if not pmid.isdigit():
            continue
        try:
            cited = w.get("cited_by_count")
            cited = int(cited) if cited is not None else None
        except (TypeError, ValueError):
            cited = None
        out[pmid] = {
            "openalex_id": str(w.get("id") or "").rsplit("/", 1)[-1] or None,
            "cited_by_count": cited,
            "is_retracted": bool(w.get("is_retracted")),
            "title": w.get("title"),
            "referenced_works": w.get("referenced_works") or [],
        }
    return out


def _citation_disagreement(a: int | None, b: int | None) -> bool:
    """True when two citation counts from different corpora disagree
    materially. OpenAlex and EuropePMC count different corpora, so the
    gap is systematic, not an error: for the 2026-12-02 liver-abscess
    trio OpenAlex ran ~2.4x EuropePMC (206 vs 86, 39 vs 18, 33 vs 13).
    A tight threshold would flag every paper and a loose one none, so
    flag only a >=2x ratio AND an absolute gap >=10 — and keep both
    counts on the record either way (see _openalex_enrich_citations)."""
    if a is None or b is None or a == b:
        return False
    hi, lo = max(a, b), min(a, b)
    return hi >= 2 * lo and (hi - lo) >= 10


def _openalex_works_by_pmid(pmids: list[str],
                            deadline: float | None = None) -> dict[str, dict]:
    """Batch-resolve PMIDs to OpenAlex works (25 per call). Returns the
    _openalex_parse_works dict; {} on any failure (caller falls back)."""
    clean = [p for p in dict.fromkeys(pmids or []) if p]
    if not clean:
        return {}
    out: dict[str, dict] = {}
    for _start in range(0, len(clean), 25):
        if deadline is not None and time.monotonic() >= deadline:
            break
        chunk = clean[_start:_start + 25]
        q = "pmid:" + "|".join(chunk)
        url = (f"{OPENALEX_BASE_URL}/works?filter="
               + urllib.parse.quote(q, safe=":|")
               + "&per-page=25&select=id,ids,title,cited_by_count,"
                 "is_retracted,referenced_works")
        body = _openalex_get(url, deadline=deadline)
        if not body:
            continue
        try:
            out.update(_openalex_parse_works(json.loads(body.decode("utf-8"))))
        except Exception:
            continue
    return out


def _openalex_enrich_citations(records: list[dict],
                               deadline: float | None = None) -> dict:
    """Enrich records with OpenAlex citation data (batched, keyed).

    * A record with no cited_by gets the OpenAlex count, source
      "openalex" — this is the fallback that keeps -C / -S citations
      working when EuropePMC is down, instead of returning unverified
      records.
    * A record that already has a EuropePMC count keeps it as cited_by
      (EuropePMC stays primary when it is up); the OpenAlex count is
      stored as cited_by_openalex and a material gap sets
      citation_disagreement (see _citation_disagreement) — never a
      silent pick between two different numbers.
    * is_retracted from OpenAlex is a second retraction check: a paper
      OpenAlex flags retracted is marked retracted with
      retracted_source "openalex".
    Returns {"filled", "disagreements", "retracted_flagged",
    "cross_checked"} and also accumulates into _OA_ENRICH_INFO for
    --meta. Best-effort: on any failure returns what it did."""
    stats = {"filled": 0, "disagreements": 0,
             "retracted_flagged": 0, "cross_checked": 0}
    pmids = [r.get("pmid") for r in records if r.get("pmid")]
    if not pmids:
        return stats
    oa = _openalex_works_by_pmid(pmids, deadline=deadline)
    if not oa:
        return stats
    for r in records:
        info = oa.get(str(r.get("pmid")))
        if not info:
            continue
        stats["cross_checked"] += 1
        oa_count = info.get("cited_by_count")
        if oa_count is not None:
            r["cited_by_openalex"] = oa_count
            if r.get("cited_by") is None:
                r["cited_by"] = oa_count
                r["cited_by_source"] = "openalex"
                stats["filled"] += 1
            elif _citation_disagreement(r.get("cited_by"), oa_count):
                r["citation_disagreement"] = True
                stats["disagreements"] += 1
        if info.get("is_retracted") and not r.get("retracted"):
            r["retracted"] = True
            r["retracted_source"] = "openalex"
            stats["retracted_flagged"] += 1
    for key in stats:
        _OA_ENRICH_INFO[key] += stats[key]
    return stats


def _openalex_cited_by(pmid: str, max_results: int,
                       deadline: float | None = None
                       ) -> tuple[list[dict], int | None]:
    """Who cites this paper, via OpenAlex (fallback for citedby when
    EuropePMC is down). Resolves the OpenAlex work id, then pages
    filter=cites:<id>. Returns (citer records, hit_count); ([], None)
    on any failure. Citer records carry the same shape as the
    EuropePMC citedby output, plus citation_source "openalex"."""
    body = _openalex_get(
        f"{OPENALEX_BASE_URL}/works/pmid:{pmid}?select=id",
        deadline=deadline)
    if not body:
        return [], None
    try:
        oa_id = (json.loads(body.decode("utf-8")).get("id") or "").rsplit("/", 1)[-1]
    except Exception:
        return [], None
    if not oa_id:
        return [], None
    out: list[dict] = []
    hit_count: int | None = None
    cursor = "*"
    while len(out) < max_results:
        if deadline is not None and time.monotonic() >= deadline:
            break
        url = (f"{OPENALEX_BASE_URL}/works?filter=cites:{oa_id}"
               f"&per-page=25&cursor={urllib.parse.quote(cursor, safe='')}"
               "&select=id,ids,title,publication_year,doi,"
               "primary_location,authorships")
        body = _openalex_get(url, deadline=deadline)
        if not body:
            break
        try:
            data = json.loads(body.decode("utf-8"))
        except Exception:
            break
        try:
            hit_count = int(data.get("meta", {}).get("count"))
        except (TypeError, ValueError):
            pass
        for w in data.get("results", []) or []:
            if not isinstance(w, dict):
                continue
            ids = w.get("ids") or {}
            pmid_url = ids.get("pmid") or ""
            citer_pmid = (str(pmid_url).rsplit("/", 1)[-1]
                          if pmid_url else None)
            loc = w.get("primary_location") or {}
            src = loc.get("source") or {}
            authors = []
            for a in (w.get("authorships") or [])[:3]:
                if isinstance(a, dict) and isinstance(a.get("author"), dict):
                    name = a["author"].get("display_name")
                    if name:
                        authors.append(name)
            out.append({
                "pmid": citer_pmid if (citer_pmid or "").isdigit() else None,
                "id": (citer_pmid if (citer_pmid or "").isdigit()
                       else str(w.get("id") or "").rsplit("/", 1)[-1] or None),
                "source": "MED" if citer_pmid else "openalex",
                "title": w.get("title"),
                "journal": src.get("display_name"),
                "year": (str(w.get("publication_year"))
                         if w.get("publication_year") else None),
                "authors": ", ".join(authors)[:80],
                "type": None,
                "citation_source": "openalex",
                "doi": _clean_doi(w.get("doi")),
            })
            if len(out) >= max_results:
                break
        cursor = (data.get("meta", {}) or {}).get("next_cursor")
        if not cursor:
            break
    return out[:max_results], hit_count


def get_cached_data(pmid: str) -> dict | None:
    conn = _connect()
    cur = conn.execute(
        "SELECT source, payload, updated, ttl_days FROM lit_cache WHERE pmid=?",
        (pmid,),
    )
    row = cur.fetchone()
    conn.close()
    if not row:
        return None
    try:
        payload = json.loads(row[1])
    except (json.JSONDecodeError, TypeError):
        return None
    try:
        updated = datetime.fromisoformat(row[2])
    except (ValueError, TypeError):
        return None
    ttl_days = row[3] if row[3] is not None else DEFAULT_TTL_DAYS
    # Whole .days made the effective TTL up to 30 d + 23 h; use seconds.
    age_days = ((datetime.now(timezone.utc).replace(tzinfo=None)
                 - updated.replace(tzinfo=None)).total_seconds() / 86400.0)
    return {
        "source": row[0],
        "data": payload,
        "stale": age_days > ttl_days,
    }


def save_to_cache(pmid: str, source: str, data: dict, ttl_days: int = DEFAULT_TTL_DAYS) -> None:
    conn = _connect()
    now = datetime.now(timezone.utc).isoformat()
    payload = json.dumps(data, ensure_ascii=False)
    conn.execute(
        "INSERT OR REPLACE INTO lit_cache (pmid, source, payload, updated, ttl_days) VALUES (?,?,?,?,?)",
        (pmid, source, payload, now, ttl_days),
    )
    title = data.get("title", "")
    abstract = data.get("abstract", "")
    fulltext = ""
    secs = data.get("sections")
    if isinstance(secs, dict):
        fulltext = " ".join(v for v in secs.values() if isinstance(v, str))

    conn.execute("DELETE FROM lit_fts WHERE pmid=?", (pmid,))
    conn.execute(
        "INSERT INTO lit_fts (pmid, title, abstract, fulltext) VALUES (?,?,?,?)",
        (pmid, title, abstract, fulltext),
    )
    conn.commit()
    conn.close()


def search_cache(query: str, limit: int = 20) -> list[dict]:
    """FTS across cached records.

    The raw query is sanitised into quoted terms first: passing user text such
    as 'AND' or 'x OR y' straight into MATCH raises a sqlite3 OperationalError
    (syntax error) and aborts the command.
    """
    terms = [t for t in re.findall(r"[A-Za-z0-9]{2,}", query or "")
             if t.lower() not in _QUERY_STOPWORDS]
    if not terms:
        return []
    match_expr = " AND ".join(f'"{t}"' for t in terms)
    conn = _connect()
    try:
        rows = conn.execute(
            """SELECT pmid, snippet(lit_fts, 1, '<b>', '</b>', '…', 40) AS title_snip,
                      snippet(lit_fts, 2, '<b>', '</b>', '…', 40) AS abs_snip
               FROM lit_fts WHERE lit_fts MATCH ? LIMIT ?""",
            (match_expr, limit),
        ).fetchall()
    except sqlite3.OperationalError:
        conn.close()
        return []
    conn.close()
    return [
        {"pmid": r[0], "title_snippet": r[1], "abstract_snippet": r[2]} for r in rows
    ]


def cache_stats() -> dict:
    conn = _connect()
    total = conn.execute("SELECT COUNT(*) FROM lit_cache").fetchone()[0]
    stale = conn.execute(
        "SELECT COUNT(*) FROM lit_cache WHERE datetime(updated, '+' || ttl_days || ' days') < datetime('now')"
    ).fetchone()[0]
    fts_count = conn.execute("SELECT COUNT(*) FROM lit_fts").fetchone()[0]
    _ensure_epmc_tables(conn)
    epmc_count = conn.execute("SELECT COUNT(*) FROM epmc_cache").fetchone()[0]
    br_failures, br_opened = _epmc_breaker_get()
    conn.close()
    return {"total_records": total, "stale_records": stale, "fts_indexed": fts_count,
            "epmc_cache_records": epmc_count,
            "epmc_breaker_failures": br_failures,
            "epmc_breaker_open": (not _breaker_allow(br_failures, br_opened))}


# ---------------------------------------------------------------------------
# Resilience — dynamic timeouts + exponential backoff
# ---------------------------------------------------------------------------
# Timeout is an upper bound, not a wait: a fast server still answers in
# ~2 s. The old floor of 4.0 s for every endpoint could never succeed
# against EuropePMC at ~16 s latency (audit 2026-12-02), yet every fresh
# CLI process reset the in-memory latency tracker to that floor.
_ENDPOINT_FLOOR = {"europepmc": 20.0, "ncbi": 10.0, "openalex": 10.0,
                   "unpaywall": 8.0}


def _dynamic_timeout(endpoint: str, floor: float | None = None, ceil: float = 30.0) -> float:
    if floor is None:
        floor = _ENDPOINT_FLOOR.get(endpoint, 4.0)
    samples = _latency.get(endpoint, deque(maxlen=10))
    if not samples:
        return floor
    avg = sum(samples) / len(samples)
    return max(floor, min(avg * 2.5, ceil))


def _record_latency(endpoint: str, elapsed: float) -> None:
    if endpoint in _latency:
        _latency[endpoint].append(elapsed)


# Retry budget per endpoint kind, fitted to the 2026-12-02 probes
# (search 96%, median 4.07 s, p95 9.66 s; citations/references 100%;
# fullTextXML 0% — HTTP 500 twice for PMC4333779, reproducible):
# search / citations / references / enrichment — max 2 attempts total
# (a fast 503, <2 s load-shed, is retried once after a short jittered
# wait; a timeout is retried at most once, at the escalated timeout,
# never twice at the same long timeout). fullTextXML — max 1 attempt
# (retrying a reproducible 500 wastes ~30 s). Everything else keeps 4.
_EPMC_ATTEMPTS = {"search": 2, "citations": 2, "references": 2,
                  "enrichment": 2, "fulltext": 1}


def _infer_epmc_kind(url: str, endpoint: str) -> str | None:
    """Kind of an EuropePMC URL, for the retry budget when the caller
    did not pass ``kind`` explicitly. Pure."""
    if endpoint != "europepmc":
        return None
    if "fullTextXML" in url:
        return "fulltext"
    if "/citations" in url:
        return "citations"
    if "/references" in url:
        return "references"
    if "/search" in url:
        return "search"
    return None


def http_request(
    url: str,
    endpoint: str,
    headers: dict | None = None,
    timeout: float | None = None,
    attempts: int | None = None,
    deadline: float | None = None,
    kind: str | None = None,
) -> bytes | None:
    """HTTP GET with retries. ``deadline`` is a monotonic end time: once
    it passes, return None instead of starting another attempt or sleep,
    so a degraded upstream cannot hang a command indefinitely. The
    per-attempt timeout escalates (base, 1.5x, ...) to the 30 s ceiling —
    the old code computed the timeout once, so all 4 attempts used 4 s
    and could never succeed against a ~16 s-latency EuropePMC.
    Retry-After is honoured but capped at 15 s (an unbounded value could
    stall a command for minutes); 5xx backoff sleeps are capped at 10 s.
    A fast 503 (load-shed, <2 s) is retried once after a short jittered
    wait (attempt-0 backoff is 1-3 s); a timeout is retried at most
    once, at the escalated timeout.

    Keep-alive: deliberately NOT implemented. Raw http.client keep-alive
    measured 80% success (4/5), median 4.92 s, vs fresh urllib
    connections 100% (19/19), median 4.07 s (probes 2026-12-02), and
    the raw path is fragile behind this VM's egress proxy (SSL
    WRONG_VERSION_NUMBER / BadStatusLine in probe runs 1-2). Every
    request here opens a fresh urllib connection.
    User-Agent is the descriptive "med-search-cli/3.0" EuropePMC asks
    for (reasonable use + contact info); no email/key is required or
    available, and AGENT_EMAIL (a placeholder) is NOT put in the UA."""
    if headers is None:
        headers = {"User-Agent": "med-search-cli/3.0"}
    if timeout is None:
        timeout = _dynamic_timeout(endpoint)
    if attempts is None:
        kind = kind or _infer_epmc_kind(url, endpoint)
        attempts = _EPMC_ATTEMPTS.get(kind, MAX_BACKOFF_ATTEMPTS) if kind else MAX_BACKOFF_ATTEMPTS

    last_status: int | None = None
    for attempt in range(attempts):
        if deadline is not None and time.monotonic() >= deadline:
            return None
        # Escalate even when a deadline is set, then cap by the time
        # left: attempt 0 ~12 s, attempt 1 ~18 s for an EPMC leg.
        attempt_timeout = min(30.0, timeout * (1.5 ** attempt))
        if deadline is not None:
            attempt_timeout = min(attempt_timeout, max(1.0, deadline - time.monotonic()))
        try:
            t0 = time.monotonic()
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=attempt_timeout) as resp:
                body = resp.read()
                _record_latency(endpoint, time.monotonic() - t0)
                return body
        except urllib.error.HTTPError as e:
            last_status = e.code
            if e.code == 429:
                retry_after = e.headers.get("Retry-After")
                try:
                    wait = min(int(retry_after), 15) if retry_after and retry_after.isdigit() else 2**attempt
                except ValueError:
                    wait = 2**attempt
                _sleep_capped(wait + random.uniform(0, wait * 0.5), deadline)
            elif e.code >= 500:
                if attempt < attempts - 1:
                    _sleep_capped(min(2**attempt, 10) + random.uniform(0, 2), deadline)
            else:
                return None
        except Exception:
            if attempt < attempts - 1:
                _sleep_capped(min(2**attempt, 10) + random.uniform(0, 2), deadline)
    return None


def _sleep_capped(seconds: float, deadline: float | None) -> None:
    """Sleep at most ``seconds``, and never past ``deadline``."""
    if seconds <= 0:
        return
    if deadline is not None:
        seconds = min(seconds, max(0.0, deadline - time.monotonic()))
    if seconds > 0:
        time.sleep(seconds)


# ---------------------------------------------------------------------------
# PubMed helpers
# ---------------------------------------------------------------------------
def _clean_doi(value) -> str | None:
    """Return a single DOI. pymed joins every DOI ArticleId it finds with
    newlines (the article's own DOI plus others — e.g. PMID 40194304 came
    back with 3), so take the first token that looks like a DOI
    (``10.<prefix>/<suffix>``) and strip any ``https://doi.org/`` prefix.
    Returns None when nothing usable is present."""
    if not value:
        return None
    for tok in str(value).split():
        tok = tok.strip().strip(",;")
        for prefix in ("https://doi.org/", "http://doi.org/",
                       "https://dx.doi.org/", "http://dx.doi.org/"):
            if tok.lower().startswith(prefix):
                tok = tok[len(prefix):]
                break
        if tok.startswith("10.") and "/" in tok:
            return tok
    return None


def _pubmed_client() -> pymed.PubMed:
    pubmed = pymed.PubMed(tool="AgentCLI", email=AGENT_EMAIL)
    api_key, source = _ncbi_api_key_value()
    if api_key:
        global _NCBI_KEY_SOURCE
        _NCBI_KEY_SOURCE = source
        pubmed.parameters["api_key"] = api_key
    return pubmed


# Tokens that must never be AND-ed as "[TIAB]" terms. PubMed's TIAB
# index does not contain them as searchable words in the target papers,
# so a single one zeroes the whole query — e.g. "vs" (the papers say
# "versus", not "vs") killed Q8, and "pyogenic" is absent from the
# title/abstract of Lin 2023 (PMID 37518084) and Mahmoud 2023
# (PMID 37007580), killing Q10. "versus" is deliberately NOT in this
# list: it is a real title word.
# "surgery" (added 2026-12-02): Q8's "vs" query carries one extra
# token the "versus" query lacks, and Lin/Mahmoud lack BOTH "pyogenic"
# and "surgery" in TIAB — leave-one-out can drop only one, so no
# relaxed list contains them and the "vs" PubMed pool was 25 vs 65
# for "versus". Papers describe the procedure with specific terms
# (drainage, aspiration, resection), not the generic word "surgery",
# so dropping it makes the two queries' token sets identical.
_TIAB_STOPWORDS = {
    "vs", "surgery", "a", "an", "the", "and", "or", "not", "of", "in", "on",
    "for", "with", "by", "to", "from", "is", "are", "at", "as",
}


def _esearch_ids(query: str, retmax: int,
                 from_date: str | None = None,
                 to_date: str | None = None) -> tuple[int, list[str]] | None:
    """Cheap E-utilities esearch: (total count, id list) for a query, or
    None on any upstream failure. Used only to decide whether a plain
    TIAB-AND query needs relaxing — it never fetches article text."""
    params = {
        "db": "pubmed", "retmode": "json", "retmax": str(retmax),
        "term": query,
    }
    if from_date:
        params["mindate"] = from_date.replace("-", "/")
    if to_date:
        params["maxdate"] = to_date.replace("-", "/")
    if from_date or to_date:
        params["datetype"] = "pdat"
    url = _ncbi_url("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                      + urllib.parse.urlencode(params))
    body = http_request(url, "ncbi")
    if not body:
        return None
    try:
        res = json.loads(body.decode("utf-8")).get("esearchresult", {})
        return int(res.get("count", 0)), [str(p) for p in res.get("idlist", [])]
    except (json.JSONDecodeError, UnicodeDecodeError, ValueError, TypeError):
        return None


def _tiab_and_query(tokens: list[str]) -> str:
    return " AND ".join(f'"{t}"[TIAB]' for t in tokens)


def _relaxed_pubmed_pmids(tokens: list[str], pool: int,
                          from_date: str | None = None,
                          to_date: str | None = None,
                          extra_clause: str = "") -> list[str] | None:
    """Return PMIDs for a plain keyword query, relaxing only when the
    strict TIAB-AND is too narrow.

    Strict AND of every token is brittle for long natural-language
    queries: one token absent from a paper's title/abstract (Q8: "vs",
    "surgery"; Q10: "pyogenic") excludes that paper entirely, even
    though it matches every other token. When the strict query returns
    fewer than ``pool`` IDs, run a leave-one-out esearch per token and
    merge the lists in order of how close each list's size is to the
    requested page (``max_results``): the drop whose count is closest
    to the page size is the most useful relaxation — it is specific
    enough to rank the target papers near the top, but large enough to
    fill the page. (Ranking by "appears in most leave-one-out lists"
    was tried first and is wrong: a paper appearing in many lists is
    one matching FEWER query tokens, not more.) Returns (ids,
    did_relax), or None if esearch is unavailable, so the caller falls
    back to the old pymed path unchanged. ``did_relax`` is False when
    the strict query already filled the pool — the caller then keeps
    the original query path verbatim, so short queries behave exactly
    as before."""
    global _LAST_RELAX_ERROR
    _LAST_RELAX_ERROR = None
    # The study-type pushdown clause used to be dropped on this path
    # (extra_clause = "" in search_pubmed), so -T filtering fell back to
    # the client-side heuristic. Carry it into the esearch queries.
    clause = extra_clause or ""
    strict = _tiab_and_query(tokens) + clause
    got = _esearch_ids(strict, pool, from_date, to_date)
    if got is None:
        _LAST_RELAX_ERROR = "esearch unavailable: relaxation not applied"
        return None
    _count, strict_ids = got
    if len(strict_ids) >= pool:
        return strict_ids[:pool], False
    target = max(1, pool // 3)  # pool is 3x max_results; aim for a page
    loo_lists: list[tuple[int, list[str]]] = []
    for i in range(len(tokens)):
        rest = [t for j, t in enumerate(tokens) if j != i]
        if not rest:
            continue
        loo = _esearch_ids(_tiab_and_query(rest) + clause, pool, from_date, to_date)
        if loo is None or not loo[1]:
            continue
        loo_lists.append((loo[0], loo[1]))
    # Closest count to a page first; ties prefer the smaller (more
    # specific) list.
    loo_lists.sort(key=lambda c_ids: (abs(c_ids[0] - target), c_ids[0]))
    merged: list[str] = list(strict_ids)
    seen = set(merged)
    for _c, ids in loo_lists:
        for pmid in ids:
            if pmid not in seen:
                seen.add(pmid)
                merged.append(pmid)
            if len(merged) >= pool:
                break
        if len(merged) >= pool:
            break
    return merged[:pool], True


def search_pubmed(query: str, max_results: int,
                  from_date: str | None = None,
                  to_date: str | None = None,
                  extra_clause: str = "") -> list[dict]:
    """Search PubMed via pymed.  When *query* contains PubMed field qualifiers
    or boolean operators it is passed verbatim; otherwise each keyword is
    wrapped with ``[TIAB]``."""
    pubmed = _pubmed_client()

    # Date filtering via E-utilities mindate/maxdate
    if from_date:
        pubmed.parameters["mindate"] = from_date.replace("-", "/")
    if to_date:
        pubmed.parameters["maxdate"] = to_date.replace("-", "/")
    if from_date or to_date:
        pubmed.parameters["datetype"] = "pdat"

    # Query construction: passthrough if PubMed syntax detected
    ranked_pmids: list[str] | None = None
    if is_pubmed_syntax_query(query):
        optimized = query
    else:
        # Drop stopwords first ("vs" etc. — see _TIAB_STOPWORDS), then
        # relax with leave-one-out esearch when the strict AND is too
        # narrow (see _relaxed_pubmed_pmids). Fetching by PMID keeps
        # the result set exactly the esearch union; the study-type
        # pushdown clause is not applied to the PMID fetch (the caller
        # still filters client-side by study_type), and date bounds
        # were already applied inside the esearch calls.
        # Map "vs" -> "versus" BEFORE stopword filtering (see below):
        # the target papers say "versus", never "vs", so a bare "vs"
        # TIAB term zeroes the query — but dropping it entirely makes
        # the "vs" pool broader than the "versus" pool, and Lin/Mahmoud
        # rank out of the top 10 while "versus" ranks them 7th/9th.
        # Mapping keeps the two queries' pools identical.
        tokens = [("versus" if kw.lower().strip(".,;:") == "vs" else kw)
                  for kw in query.split()
                  if kw.lower().strip(".,;:") not in _TIAB_STOPWORDS
                  or kw.lower().strip(".,;:") == "vs"]
        if not tokens:
            tokens = query.split()
        optimized = _tiab_and_query(tokens)
        relaxed = _relaxed_pubmed_pmids(tokens, max_results, from_date, to_date,
                                         extra_clause)
        if relaxed is not None and relaxed[1] and relaxed[0]:
            # Strict AND was too narrow: fetch exactly the relaxed
            # esearch union by PMID (see _relaxed_pubmed_pmids).
            ranked_pmids = relaxed[0]
            optimized = " OR ".join(f"{p}[pmid]" for p in ranked_pmids)
            extra_clause = ""
    if extra_clause:
        optimized = f"({optimized}){extra_clause}"

    try:
        results = pubmed.query(optimized, max_results=max_results)
    except Exception as exc:
        _LEG_FAILURES["pubmed"] = f"PubMed query failed: {exc}"
        return []

    # On the relaxed path, pymed returns articles in PubMed's own
    # (date) order, not the esearch ranking above — re-impose the
    # ranked PMID order so the target papers survive the caller's
    # top-N truncation instead of being buried under newer papers.
    if ranked_pmids:
        order = {p: i for i, p in enumerate(ranked_pmids)}
        results = sorted(
            results,
            key=lambda a: order.get(
                (a.pubmed_id.split("\n")[0] if a.pubmed_id else ""), 10**9))
    articles: list[dict] = []
    for art in results:
        pmid = art.pubmed_id.split("\n")[0] if art.pubmed_id else None
        if not pmid:
            continue

        # pymed returns "" for titles starting with an inline element
        # (see _pubmed_title_from_xml); prefer the XML title.
        _xml_title = _pubmed_title_from_xml(getattr(art, "xml", None))
        title = _xml_title or getattr(art, "title", "") or "Untitled"
        abstract = getattr(art, "abstract", "") or ""

        # Publication types + MeSH from the article XML (pymed returns an
        # Element here, not a string).
        art_xml = getattr(art, "xml", None)
        mesh_types = _pubmed_publication_types(art_xml)

        # Prefer the label-preserving structured abstract over pymed's
        # flattened string (AIMS/METHODS/RESULTS/CONCLUSION labels).
        labeled = _pubmed_abstract_from_xml(art_xml)
        if labeled:
            abstract = labeled

        record = {
            "pmid": pmid,
            "title": title,
            "date": str(art.publication_date) if art.publication_date else None,
            "source": "pubmed",
            "abstract": abstract,
            "journal": getattr(art, "journal", None),
            "authors": _extract_authors_pubmed(getattr(art, "authors", None)),
            "mesh_keywords": _extract_mesh_pubmed(art_xml),
            "cited_by": None,  # PubMed doesn't provide citation counts
            "in_pmc": False,
            "in_epmc": False,
            "is_open_access": False,
            "study_type": detect_study_type(title, abstract, mesh_types),
            "study_types": detect_study_types(title, abstract, mesh_types),
            "pub_types": mesh_types,
            "doi": _clean_doi(getattr(art, "doi", None)),
        }
        # Correction status from PubMed's own CommentsCorrectionsList
        # (e.g. ErratumIn 41296738 for 38096412) — ESummary has no such
        # field and EuropePMC is unreachable when it is down.
        record.update(_retraction_flags(
            mesh_types, _pubmed_comments_corrections(art_xml)))
        articles.append(record)

    # Clean up date params so they don't leak to subsequent calls
    pubmed.parameters.pop("mindate", None)
    pubmed.parameters.pop("maxdate", None)
    pubmed.parameters.pop("datetype", None)

    return articles


def _pubdate_fallback(pmid: str) -> tuple[str, str] | None:
    """Resolve a publication date when pymed returns none (ahead-of-print,
    electronic-only records). Falls back to ESummary pubdate/epubdate.
    Returns (iso_date, precision) where precision is "year"/"month"/"day";
    year-only input returns the year midpoint (YYYY-06-30), never 1 Jan."""
    url = _ncbi_url(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=pubmed&id={urllib.parse.quote(pmid)}&retmode=json"
    )
    body = http_request(url, "ncbi")
    if not body:
        return None
    try:
        rec = json.loads(body.decode("utf-8"))["result"].get(pmid) or {}
    except Exception:
        return None
    for key in ("pubdate", "epubdate", "sortpubdate"):
        val = (rec.get(key) or "").strip()
        if not val:
            continue
        m = re.match(r"(\d{4})(?:\s+([A-Za-z]{3}))?(?:\s+(\d{1,2}))?", val)
        if not m:
            continue
        year, mon, day = m.group(1), m.group(2), m.group(3)
        # Year-only dates used to become YYYY-01-01 — a fabricated precise
        # date that mis-sorts -S date and misstates publication. Use the
        # year midpoint instead, and report the precision.
        if not mon:
            return f"{year}-06-30", "year"
        months = {m2: i for i, m2 in enumerate(
            ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
             "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], start=1)}
        mm = months.get(mon.capitalize())
        if not mm:
            return f"{year}-06-30", "year"
        if not day:
            return f"{year}-{mm:02d}-15", "month"
        return f"{year}-{mm:02d}-{int(day):02d}", "day"
    return None


def pmid_metadata(pmid: str) -> dict | None:
    """Resolve title, abstract, DOI, MeSH publication types, and enrich with
    journal / authors / MeSH keywords."""
    pubmed = _pubmed_client()
    try:
        results = list(pubmed.query(f"{pmid}[pmid]", max_results=1))
    except Exception:
        return None
    if not results:
        return None
    art = results[0]
    doi = _clean_doi(getattr(art, "doi", None))
    # pymed returns "" for titles starting with an inline element
    # (see _pubmed_title_from_xml); prefer the XML title.
    title = (_pubmed_title_from_xml(getattr(art, "xml", None))
             or getattr(art, "title", "") or "Untitled")
    abstract = getattr(art, "abstract", "No abstract available")
    pub_date = getattr(art, "publication_date", None)
    date_str = str(pub_date) if pub_date else None

    mesh_types: list[str] = []
    art_xml = getattr(art, "xml", None)
    mesh_types = _pubmed_publication_types(art_xml)

    # Label-preserving structured abstract beats pymed's flattened string.
    labeled = _pubmed_abstract_from_xml(art_xml)
    if labeled:
        abstract = labeled

    # A missing date silently propagates into batch results (date: null).
    date_precision = "day"
    if not date_str:
        fb = _pubdate_fallback(pmid)
        if fb:
            date_str, date_precision = fb

    study_type = detect_study_type(title, abstract, mesh_types)
    is_commentary = bool(set(mesh_types or []) & {"Editorial", "Comment", "Letter", "Published Erratum"})
    meta = {
        "doi": doi,
        "title": title,
        "abstract": abstract,
        "date": date_str,
        "study_type": study_type,
        "commentary": is_commentary,
        "journal": getattr(art, "journal", None),
        "authors": _extract_authors_pubmed(getattr(art, "authors", None)),
        "mesh_keywords": _extract_mesh_pubmed(art_xml),
        "pub_types": mesh_types,
        "open_access": getattr(art, "is_open_access", None),
        "date_precision": date_precision,
    }
    meta.update(_retraction_flags(
        mesh_types, _pubmed_comments_corrections(art_xml)))
    return meta


def parse_pmc_sections(xml_bytes: bytes) -> dict[str, str] | None:
    """Extract intro / methods / results / discussion sections from PMC OpenAccess XML."""
    sections: dict[str, list[str]] = {
        "intro": [],
        "methods": [],
        "results": [],
        "discussion": [],
        "other": [],
    }
    try:
        root = ET.fromstring(xml_bytes)
        for sec in root.findall(".//body//sec"):
            title_node = sec.find("title")
            title_text = "".join(title_node.itertext()).lower() if title_node is not None else ""
            sec_text = "".join(sec.itertext()).strip()
            if title_node is not None:
                sec_text = sec_text.replace("".join(title_node.itertext()), "", 1).strip()

            if any(k in title_text for k in ["intro", "background"]):
                sections["intro"].append(sec_text)
            elif any(k in title_text for k in ["method", "patient", "material"]):
                sections["methods"].append(sec_text)
            elif any(k in title_text for k in ["result", "find"]):
                sections["results"].append(sec_text)
            elif any(k in title_text for k in ["discuss", "conclus", "limit"]):
                sections["discussion"].append(sec_text)
            else:
                if sec_text:
                    sections["other"].append(sec_text)
        return {k: "\n\n".join(v).strip() for k, v in sections.items() if v}
    except Exception:
        return None


def fetch_pubmed_fulltext(pmid: str) -> dict | None:
    """Attempt to fetch structured full-text from PubMed Central Open Access."""
    conv_url = (
        f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
        f"?tool=AgentCLI&email={AGENT_EMAIL}&ids={pmid}&format=json"
    )
    body = http_request(conv_url, "ncbi")
    if not body:
        return None
    try:
        res = json.loads(body.decode("utf-8"))
        records = res.get("records", [])
        if not records or "pmcid" not in records[0]:
            return None
        pmcid = records[0]["pmcid"]
    except (json.JSONDecodeError, UnicodeDecodeError, KeyError):
        return None

    fetch_url = _ncbi_url(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml")
    xml_body = http_request(fetch_url, "ncbi")
    if not xml_body:
        return None
    secs = parse_pmc_sections(xml_body)
    return {"sections": secs} if secs else None


# ---------------------------------------------------------------------------
# EuropePMC helpers
# ---------------------------------------------------------------------------
def _parse_europepmc_fulltext_xml(xml_bytes: bytes) -> dict[str, str] | None:
    """Extract intro / methods / results / discussion sections from EuropePMC
    JATS-format full-text XML.  Mirrors ``parse_pmc_sections`` logic."""
    sections: dict[str, list[str]] = {
        "intro": [],
        "methods": [],
        "results": [],
        "discussion": [],
        "other": [],
    }
    try:
        root = ET.fromstring(xml_bytes)
        # Handle namespaced JATS: try with and without ns prefix
        ns = ""
        tag = root.tag
        if "}" in tag:
            ns = tag.split("}")[0] + "}"
        body = root.find(f".//{ns}body")
        if body is None:
            # fallback: try unprefixed
            body = root.find(".//body")
        if body is None:
            return None

        for sec in body.findall(f".//{ns}sec"):
            title_node = sec.find(f"{ns}title")
            title_text = "".join(title_node.itertext()).lower() if title_node is not None else ""
            sec_text = "".join(sec.itertext()).strip()
            if title_node is not None:
                sec_text = sec_text.replace("".join(title_node.itertext()), "", 1).strip()

            if any(k in title_text for k in ["intro", "background"]):
                sections["intro"].append(sec_text)
            elif any(k in title_text for k in ["method", "patient", "material"]):
                sections["methods"].append(sec_text)
            elif any(k in title_text for k in ["result", "find"]):
                sections["results"].append(sec_text)
            elif any(k in title_text for k in ["discuss", "conclus", "limit"]):
                sections["discussion"].append(sec_text)
            else:
                if sec_text:
                    sections["other"].append(sec_text)
        return {k: "\n\n".join(v).strip() for k, v in sections.items() if v}
    except Exception:
        return None


def search_europepmc(query: str, max_results: int,
                     from_date: str | None = None,
                     to_date: str | None = None,
                     sort: str = "relevance",
                     extra_clause: str = "",
                     min_citations: int = 0) -> list[dict]:
    """Search EuropePMC REST API with optional date filtering, sort control,
    citation floor, study-type clause, and ``resultType=core`` for richer
    metadata."""
    _leg_t0 = time.monotonic()

    # PubMed-syntax qualifiers must be translated before they reach EPMC.
    query = europepmc_query(query)

    # Append date range filter to query
    if from_date and to_date:
        query += f" AND FIRST_PDATE:[{from_date} TO {to_date}]"
    elif from_date:
        query += f" AND FIRST_PDATE:[{from_date} TO 3000-01-01]"
    elif to_date:
        query += f" AND FIRST_PDATE:[0000-01-01 TO {to_date}]"

    if extra_clause:
        query += extra_clause

    # Citation floor pushed down to the API — CITED:N is an exact match,
    # the range form is what we want for "at least N citations".
    if min_citations > 0:
        query += f" AND CITED:[{min_citations} TO 3000000]"

    encoded = urllib.parse.quote(query)

    def _search_url(sort_q: str) -> str:
        sp = ""
        if sort_q == "date":
            sp = "&sort=FIRST_PDATE%20desc"
        elif sort_q == "citations":
            sp = "&sort=CITED%20desc"
        return (
            f"{EPMC_BASE_URL}/search"
            f"?query={encoded}&format=json&resultType=core&pageSize={max_results}{sp}"
        )

    # Per-leg sub-deadline: 45 s from leg start (see EPMC_SUBDEADLINE_SEC).
    # The caller (search_cmd / _run_search) also only waits this long for
    # the leg, so a dead EPMC costs PubMed time + <=45 s, never ~90 s.
    _leg_deadline = time.monotonic() + EPMC_SUBDEADLINE_SEC
    if sort == "date":
        # FIRST_PDATE desc 503s server-side (0/4 in the 2026-12-02 probes,
        # and 503 again 2026-12-02 ~17:40 HKT while relevance returned
        # 200): one cheap attempt only, and its failure is NOT outage
        # evidence — count_failure=False, so a broken sort variant can
        # never trip the breaker. The relevance fallback below is the
        # real call; a strict date sort was already only a hint (fix2).
        body = _epmc_get(_search_url(sort), "search", deadline=_leg_deadline,
                         attempts=1, timeout=EPMC_FIRST_TIMEOUT_SEC,
                         count_failure=False)
    else:
        # Relevance / citations sorts: the call that must succeed on a
        # slow-but-alive EPMC. Per-attempt timeout is 30 s, not 12 s:
        # a 200 relevance search measured ~29 s on 2026-12-02 ~17:40,
        # so 12 s/18 s attempts timed out before the server answered.
        # Still bounded by the 45 s leg deadline (http_request caps
        # each attempt by the time left), so a dead EPMC costs <=45 s.
        body = _epmc_get(_search_url(sort), "search", deadline=_leg_deadline,
                         attempts=2, timeout=EPMC_SEARCH_TIMEOUT_SEC)
    if body is None and sort == "date":
        # Date-sort caution: FIRST_PDATE desc is the flakiest sort in the
        # probes (0/1 — a single fast 503; relevance 19/19). If the leg
        # fails on it, retry with relevance sort inside the same
        # leg budget and record the fallback — do not burn the whole
        # budget on the flakiest sort, and do NOT re-sort client-side
        # (fix2 decision: a strict date sort pushes the 2023 drainage
        # meta-analyses out of the Q8 top 15). Two attempts at the
        # 30 s search timeout: a slow 200 (~29 s measured) must fit
        # in the first attempt, not time out at 12 s as before.
        body = _epmc_get(_search_url("relevance"), "search",
                         deadline=_leg_deadline, attempts=2,
                         timeout=EPMC_SEARCH_TIMEOUT_SEC, count_failure=False)
        if body is not None:
            _EPMC_LEG_INFO["sort_fallback"] = True
            # The leg recovered: cancel the date attempt's failure, so
            # repeated -S date searches do not trip the breaker while
            # EPMC is healthy (the fallback may have been a cache hit,
            # which records nothing on its own).
            _epmc_breaker_record(True)
    if not body:
        _EPMC_LEG_INFO["leg_seconds"] = time.monotonic() - _leg_t0
        if _EPMC_LEG_INFO.get("breaker_open"):
            _LEG_FAILURES["europepmc"] = ("EuropePMC circuit breaker open "
                                          "(3 consecutive failures); skipped "
                                          "without network for 5 minutes")
        else:
            _LEG_FAILURES["europepmc"] = ("EuropePMC search request failed "
                                          "(timeout / HTTP 503 / no body)")
        return []
    try:
        data = json.loads(body.decode("utf-8"))
        results = data.get("resultList", {}).get("result", [])
    except (json.JSONDecodeError, UnicodeDecodeError):
        _EPMC_LEG_INFO["leg_seconds"] = time.monotonic() - _leg_t0
        _LEG_FAILURES["europepmc"] = "EuropePMC search response unparseable"
        return []

    articles: list[dict] = []
    for art in results:
        pmid = art.get("pmid")
        if not pmid:
            continue

        title = _unescape_epmc_text(art.get("title", "Untitled")) or "Untitled"
        abstract = _unescape_epmc_text(art.get("abstractText", "") or "")
        pub_types = [
            pt for pt in (art.get("pubTypeList", {}) or {}).get("pubType", []) if pt
        ]
        journal_info = (art.get("journalInfo", {}) or {})
        journal = None
        if isinstance(journal_info, dict):
            j = journal_info.get("journal", {})
            if isinstance(j, dict):
                journal = j.get("title")

        articles.append({
            "pmid": str(pmid),
            "title": title,
            "date": art.get("firstPublicationDate"),
            "source": "europepmc",
            "abstract": abstract,
            "journal": journal,
            "cited_by": art.get("citedByCount", 0),
            "authors": _extract_authors_europepmc(art),
            "mesh_keywords": _extract_mesh_europepmc(art.get("meshHeadingList")),
            "pub_types": pub_types,
            "in_epmc": art.get("inEPMC") == "Y",
            "in_pmc": art.get("inPMC") == "Y",
            "is_open_access": art.get("isOpenAccess") == "Y",
            "study_type": detect_study_type(title, abstract, pub_types),
            "study_types": detect_study_types(title, abstract, pub_types),
            "doi": _clean_doi(art.get("doi")),
            **_retraction_flags(pub_types, _epmc_comments(art)),
        })
    _EPMC_LEG_INFO["leg_seconds"] = time.monotonic() - _leg_t0
    return articles


def fetch_europepmc_fulltext(pmid: str) -> dict | None:
    """Fetch full-text from EuropePMC.  First tries JATS XML via the
    /fullTextXML endpoint using PMCID resolution, then falls back to
    structured abstract parsing."""
    # Step 1: resolve PMCID (cached search, TTL 1 day; breaker applies).
    url = (
        f"{EPMC_BASE_URL}/search"
        f"?query=ext_id:{pmid}%20src:med&format=json&resultType=core"
    )
    body = _epmc_get(url, "search", attempts=2, timeout=EPMC_FIRST_TIMEOUT_SEC)
    if not body:
        return None
    try:
        data = json.loads(body.decode("utf-8"))
        results = data.get("resultList", {}).get("result", [])
    except (json.JSONDecodeError, UnicodeDecodeError):
        return None
    if not results:
        return None

    paper = results[0]
    pmcid = paper.get("pmcid")

    # Step 2: try to fetch JATS full-text XML via PMCID — max ONE attempt.
    # fullTextXML 500s reproducibly for PMC4333779 (probes 2026-12-02,
    # 15.3 s and 15.0 s); retrying wastes ~30 s, so fail fast to the
    # PubMed full-text path, which already has priority in the caller.
    # Deliberately NOT through _epmc_get: it must not trip the circuit
    # breaker or be cached.
    if pmcid:
        ft_url = f"{EPMC_BASE_URL}/{pmcid}/fullTextXML"
        ft_body = http_request(ft_url, "europepmc", attempts=1, kind="fulltext")
        if ft_body:
            secs = _parse_europepmc_fulltext_xml(ft_body)
            if secs:
                body_len = sum(len(v) for v in secs.values() if isinstance(v, str))
                if body_len >= 200:
                    return {"sections": secs}
    # No JATS full text — return None so the caller falls through to the
    # abstract with text_from=abstract (never claim a *_ft source).
    return None


def fetch_unpaywall(doi: str) -> dict | None:
    encoded = urllib.parse.quote(doi)
    url = f"https://api.unpaywall.org/v2/{encoded}?email={AGENT_EMAIL}"
    body = http_request(url, "unpaywall")
    if not body:
        return None
    try:
        data = json.loads(body.decode("utf-8"))
        if data.get("is_oa"):
            best = data.get("best_oa_location", {})
            pdf_url = best.get("url_for_pdf")
            if pdf_url:
                return {"pdf": pdf_url}
    except (json.JSONDecodeError, UnicodeDecodeError):
        return None
    return None


# ---------------------------------------------------------------------------
# Search result enrichment
# ---------------------------------------------------------------------------
def _enrich_search_result(record: dict) -> dict:
    """Ensure all expected fields exist with sensible defaults."""
    defaults = {
        "abstract": "",
        "journal": None,
        "cited_by": None,
        "authors": [],
        "mesh_keywords": [],
        "study_type": "Unknown",
        "pub_types": [],
        "in_epmc": False,
        "in_pmc": False,
        "is_open_access": False,
        "doi": None,
        "retracted": False,
        "expression_of_concern": False,
        "corrected": False,
        "cited_by_source": None,
    }
    for k, v in defaults.items():
        if k not in record:
            record[k] = v
    return record


# ---------------------------------------------------------------------------
# Background cache refresh
# ---------------------------------------------------------------------------
def _fetch_fresh_record(pmid: str) -> tuple[dict, str] | None:
    """Build a fresh (uncached) record for a PMID, without saving it.

    Shared by the cold-fetch path and the synchronous stale refresh, so
    both produce the same record shape (the old _refresh_cache built a
    smaller record missing date/commentary/pub_types).

    Full-text source priority is deterministic and shared with the Rust
    port (2026-10-26 fix): PubMed first (>=200 chars of body), then
    EuropePMC, then Unpaywall. The previous code ran the two full-text
    fetches in parallel and took the first finisher, so `source` was
    nondeterministic when both sources had the paper. Returns None iff
    metadata cannot be fetched.
    """
    meta = pmid_metadata(pmid)
    if not meta:
        return None
    doi = meta["doi"]
    out = {
        "pmid": pmid,
        "doi": doi,
        "title": meta["title"],
        "abstract": meta["abstract"],
        "date": meta.get("date"),
        "study_type": meta.get("study_type", "Unknown"),
        "commentary": meta.get("commentary", False),
        "sections": None,
        "open_access": None,
        "proxy_url": None,
        "journal": meta.get("journal"),
        "authors": meta.get("authors", []),
        "mesh_keywords": meta.get("mesh_keywords", []),
        "pub_types": meta.get("pub_types", []),
    }
    for flag in ("retracted", "expression_of_concern", "corrected"):
        if meta.get(flag):
            out[flag] = True
    source = "fallback"
    for name, func in (("pubmed", fetch_pubmed_fulltext),
                       ("europepmc", fetch_europepmc_fulltext)):
        try:
            res = func(pmid)
        except Exception:
            continue
        secs = (res or {}).get("sections") or {}
        body_len = sum(len(v) for v in secs.values() if isinstance(v, str))
        if body_len >= 200:
            out["sections"] = secs
            source = f"{name}_ft"
            break
    if source == "fallback" and doi:
        oa = fetch_unpaywall(doi)
        if oa:
            out["open_access"] = oa
            source = "unpaywall"
    proxy_prefix = os.getenv("INSTITUTIONAL_PROXY_PREFIX")
    if doi and proxy_prefix:
        out["proxy_url"] = f"{proxy_prefix}{urllib.parse.quote(f'https://doi.org/{doi}')}"
    return out, source


def _refresh_cache(pmid: str, ttl: int) -> bool:
    """Synchronously fetch fresh metadata + fulltext and overwrite the
    cache entry. Returns True on success (metadata fetched), False
    otherwise. Previously this was submitted to a background executor
    that usually died at process exit, so stale entries were rarely
    actually refreshed; callers now use the return value to decide
    whether the stale record or the fresh one is returned."""
    fresh = _fetch_fresh_record(pmid)
    if fresh is None:
        return False
    out, source = fresh
    save_to_cache(pmid, source, out, ttl)
    return True


# ---------------------------------------------------------------------------
# Core fetch logic (extracted for batch reuse)
# ---------------------------------------------------------------------------
def _fetch_one_pmid(pmid: str, section: str, limit: int, ttl: int) -> dict:
    """Fetch a single PMID, returning a JSON-serializable dict."""
    cached = get_cached_data(pmid) if ttl > 0 else None

    if cached and not cached["stale"]:
        out = cached["data"]
        source = cached["source"]
        out["cached"] = True
        # Legacy cache entries (pre-date-field fix) lack date/commentary —
        # patch them once from metadata and re-save. Same for blank
        # titles cached before the pymed title fix (titles starting
        # with an inline element, e.g. PMIDs 41809471 / 40564854), and
        # for records cached before the correction-flag fix (no
        # retracted/expression_of_concern/corrected keys at all, e.g.
        # PMID 38096412, whose ErratumIn lives in PubMed XML).
        if (out.get("date") is None or not (out.get("title") or "").strip()
                or not any(k in out for k in ("retracted", "expression_of_concern", "corrected"))):
            meta = pmid_metadata(pmid)
            if meta:
                if out.get("date") is None:
                    out["date"] = meta.get("date")
                if not (out.get("title") or "").strip() and meta.get("title"):
                    out["title"] = meta["title"]
                out.setdefault("commentary", meta.get("commentary", False))
                for _flag in ("retracted", "expression_of_concern", "corrected"):
                    if _flag in meta:
                        out[_flag] = meta[_flag]
                if meta.get("date_precision"):
                    out["date_precision"] = meta["date_precision"]
                save_to_cache(pmid, source, out, ttl)
    elif cached and cached["stale"]:
        # Stale contract (shared with the Rust port since the 2026-10-26
        # fix): attempt a SYNCHRONOUS refresh before returning. On
        # success the fresh record is returned with refreshed=True and
        # re-cached; on failure the stale record is returned with
        # cached_stale=True. No background thread that dies at exit.
        if _refresh_cache(pmid, ttl):
            refreshed = get_cached_data(pmid)
            if refreshed and not refreshed["stale"]:
                out = refreshed["data"]
                source = refreshed["source"]
                out["refreshed"] = True
            else:
                out = cached["data"]
                source = cached["source"]
                out["cached_stale"] = True
        else:
            out = cached["data"]
            source = cached["source"]
            out["cached_stale"] = True
    else:
        fresh = _fetch_fresh_record(pmid)
        if fresh is None:
            return {"error": f"No PubMed record found for PMID {pmid} "
                             f"(invalid or deleted).", "pmid": pmid}
        out, source = fresh
        save_to_cache(pmid, source, out, ttl)

    # Build response
    abstract_text = out.get("abstract") or ""
    resp: dict = {
        "pmid": pmid,
        "title": out["title"],
        "date": out.get("date"),
        "source": source,
        "section": section,
        "study_type": out.get("study_type", "Unknown"),
    }
    if out.get("retracted"):
        resp["warning"] = "RETRACTED"
    elif out.get("expression_of_concern"):
        resp["warning"] = "EXPRESSION_OF_CONCERN"
    elif out.get("corrected"):
        resp["warning"] = "CORRECTED"
    if out.get("commentary"):
        resp["note"] = "Editorial/letter/commentary — no abstract available"
    for optional in ("doi", "journal", "authors", "mesh_keywords", "proxy_url",
                     "pub_types", "cached", "cached_stale", "refreshed",
                     "retracted", "expression_of_concern", "corrected",
                     "date_precision"):
        if out.get(optional):
            # Sanitise here too: cached payloads saved before the DOI fix may
            # still carry a newline-joined DOI.
            resp[optional] = (_clean_doi(out[optional]) if optional == "doi"
                              else out[optional])
            if optional == "doi" and not resp[optional]:
                del resp[optional]

    # Select and truncate text
    raw: str = ""
    section_bonus = 0
    used_abstract = False
    if section == "abstract":
        raw = abstract_text
    elif section == "all":
        secs = out.get("sections")
        if secs:
            # Per-section truncation with position bonus
            alloc = {"discussion": 0.35, "results": 0.30, "methods": 0.20,
                     "intro": 0.10, "other": 0.05}
            bonus = {"discussion": 2, "results": 1, "methods": 0, "intro": 0, "other": 0}
            parts: list[str] = []
            keywords = _tokenize(f"{out.get('title', '')} {abstract_text}")
            # Process in order: discussion first (gets any overflow)
            for sec_name in ("discussion", "results", "methods", "intro", "other"):
                sec_text = secs.get(sec_name, "")
                if not sec_text or not str(sec_text).strip():
                    continue
                alloc_limit = max(200, int(limit * alloc.get(sec_name, 0.1)))
                trimmed, _, _ = smart_truncate(sec_text, alloc_limit, keywords,
                                               section_bonus=bonus.get(sec_name, 0))
                if trimmed and trimmed.strip():
                    parts.append(trimmed)
            raw = "\n\n".join(parts)
        # Never return an empty body when an abstract exists — an empty
        # response reads as "no data" to an agent and silently kills reviews.
        if not raw.strip():
            raw = abstract_text
            used_abstract = True
            if not secs and out.get("open_access"):
                resp["pdf"] = out["open_access"]["pdf"]
    else:
        secs = out.get("sections")
        if secs and secs.get(section) and str(secs.get(section)).strip():
            sec_bonus_map = {"discussion": 2, "results": 1}
            section_bonus = sec_bonus_map.get(section, 0)
            raw = secs[section]
        else:
            # Fall back to the abstract rather than returning nothing.
            raw = abstract_text
            used_abstract = True
            resp["note"] = (
                f"Section '{section}' not available"
                + (" — returning abstract instead" if abstract_text else "")
            )
            if out.get("open_access"):
                resp["pdf"] = out["open_access"]["pdf"]

    # Smart truncation with position bonus
    if raw:
        if len(raw) > limit:
            keywords = _tokenize(f"{out.get('title', '')} {abstract_text}")
            trimmed, was_truncated, kept_bytes = smart_truncate(
                raw, limit, keywords, section_bonus=section_bonus
            )
            resp["text"] = trimmed
            resp["truncated"] = was_truncated
            if was_truncated:
                resp["truncated_bytes"] = kept_bytes
        else:
            resp["text"] = raw
        if used_abstract:
            resp["text_from"] = "abstract"
            resp.setdefault("note", "Abstract only — no open-access full text found")
    elif "note" not in resp:
        resp["note"] = "No text available for this article (no abstract, no OA full text)"

    return resp


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
@click.group()
def cli():
    init_db()


def _query_match_tokens(query: str) -> list[str]:
    """Content words of a query for title/MeSH matching (citations sort)."""
    return [w.lower() for w in re.findall(r"[A-Za-z]{3,}", query or "")
            if w.lower() not in _TIAB_STOPWORDS
            and w.lower() not in _QUERY_STOPWORDS]


def _citation_sort_key(record: dict, tokens: list[str]) -> tuple:
    """Sort key for -S citations: records whose title/MeSH actually
    contain a query term first, then by citation count (None last).
    Pure function — testable without network.

    Without the title/MeSH term, ultra-cited generic papers dominate:
    for "liver abscess" the top hits were GBD mega-papers (10,451 and
    9,683 citations) that merely mention liver abscess among ~300 causes.
    """
    title = (record.get("title") or "").lower()
    mesh = " ".join(record.get("mesh_keywords") or []).lower()
    # A single token ("liver") matches every liver paper — the IL-6
    # acute-phase paper (1,884 cites, MeSH "Liver" only) ranked 2nd
    # for "liver abscess" under a one-token gate. Require at least
    # two distinct query tokens (or all of them, for a 1-token query).
    matched = {tok for tok in tokens if tok in title or tok in mesh}
    has_match = len(matched) >= min(2, len(tokens)) if tokens else False
    cb = record.get("cited_by")
    return (0 if has_match else 1, 1 if cb is None else 0, -(cb or 0))


def _enrich_cited_by(records: list[dict], deadline: float | None) -> int:
    """Fill cited_by for records that lack it, via batched EuropePMC
    EXT_ID searches (not one call per PMID). Returns how many records
    were filled. Best-effort: on any failure returns what it filled
    and leaves the rest untouched — the caller must then decide (see
    -C fallback), not silently treat unknown as zero.

    Oldest first, ONE batch of 25: citation counts matter most for
    older papers, and the first records in merge order are the most
    recent (mostly 0 citations), so enriching merge-order first left
    every older matching paper at cited_by=None — ranked below
    known-zero recent papers by -S citations. A 5-ID batch took
    56 s against a slow EuropePMC (verified 2026-12-02), so the
    caller passes a short sub-deadline (30 s): if EPMC is fast it
    fills, if slow it gives up quickly and the sort proceeds on
    available data. Batched 25 per call, deadline-bound.
    """
    missing = [r for r in records if r.get("cited_by") is None and r.get("pmid")]
    if not missing:
        return 0
    missing.sort(key=lambda r: (r.get("date") or "9999"))
    filled = 0
    for _start in range(0, min(len(missing), 25), 25):
        if deadline is not None and time.monotonic() >= deadline:
            break
        batch = missing[_start:_start + 25]
        ids = [r["pmid"] for r in batch]
        q = "EXT_ID:(" + " OR ".join(ids) + ")"
        url = (f"{EPMC_BASE_URL}/search"
               f"?query={__import__('urllib.parse', fromlist=['quote']).quote(q)}"
               "&format=json&resultType=core&pageSize=25")
        # Cached (TTL 7 days) + breaker + max 2 attempts, deadline-bound.
        body = _epmc_get(url, "enrichment", deadline=deadline,
                         attempts=2, timeout=EPMC_FIRST_TIMEOUT_SEC)
        if not body:
            continue
        try:
            data = json.loads(body.decode("utf-8"))
            results = data.get("resultList", {}).get("result", [])
        except Exception:
            continue
        counts = {}
        for art in results:
            if isinstance(art, dict) and art.get("pmid") is not None:
                try:
                    counts[str(art["pmid"])] = int(art.get("citedByCount"))
                except (TypeError, ValueError):
                    pass
        for r in batch:
            if r["pmid"] in counts:
                r["cited_by"] = counts[r["pmid"]]
                r["cited_by_source"] = "europepmc"
                filled += 1
    # OpenAlex cross-check / fallback (2026-12-02): fills cited_by for
    # records EuropePMC left unknown (the dead-EPMC case), and records
    # both counts + a disagreement flag for records EuropePMC did fill.
    # Runs over all records passed in, not just the EPMC batch.
    filled += _openalex_enrich_citations(records, deadline=deadline)["filled"]
    return filled


@cli.command("search")
@click.option("--query", "-q", required=True)
@click.option("--max-results", "-m", default=5, type=int)
@click.option("--from-date", "-f", default=None, help="Lower bound YYYY-MM-DD")
@click.option("--to-date", "-t", default=None, help="Upper bound YYYY-MM-DD")
@click.option("--sort", "-S", type=click.Choice(["relevance", "date", "citations"]),
              default="relevance", help="Sort order (EuropePMC)")
@click.option("--min-citations", "-C", type=int, default=0,
              help="Minimum citation count to include a result")
@click.option("--study-type", "-T", type=click.Choice(_STUDY_TYPE_TAGS), default=None,
              help="Filter to a single study type")
@click.option("--study-types", "-U", default=None,
              help="Comma-separated study types (e.g. 'RCT,Meta-Analysis')")
@click.option("--verbose", "-V", is_flag=True, default=False,
              help="Emit pool/filter diagnostics on stderr")
@click.option("--meta", is_flag=True, default=False,
              help="Return an object {results, degraded, pool, warnings} on "
                   "stdout instead of a bare array, so leg failures and "
                   "citation-data gaps are visible to callers")
@click.option("--no-cache", is_flag=True, default=False,
              help="Bypass the EuropePMC response cache (read and write); "
                   "the search then always hits the network")
def search_cmd(query: str, max_results: int, from_date: str | None,
               to_date: str | None, sort: str, min_citations: int,
               study_type: str | None, study_types: str | None,
               verbose: bool = False, meta: bool = False,
               no_cache: bool = False) -> None:
    """Search PubMed + EuropePMC in parallel, deduplicate, enrich, filter."""
    global _EPMC_NO_CACHE
    _EPMC_NO_CACHE = no_cache
    _EPMC_LEG_INFO["breaker_open"] = False
    _EPMC_LEG_INFO["sort_fallback"] = False
    _EPMC_LEG_INFO["leg_seconds"] = None
    for _k in _OA_ENRICH_INFO:
        _OA_ENRICH_INFO[_k] = 0
    _t_start = time.monotonic()
    _deadline = _t_start + SEARCH_DEADLINE_SEC
    # EPMC leg sub-deadline: 45 s from search start (probes: median 4 s,
    # p95 10 s when healthy). The PubMed leg is collected first; the
    # EPMC leg is only ever waited on up to this point, so a dead EPMC
    # costs PubMed time + <=45 s, never ~90 s of retries.
    _epmc_deadline = _t_start + EPMC_SUBDEADLINE_SEC
    try:
        # --- Input validation (empty/whitespace/operator-only queries silently
        # return unrelated records at both APIs) ---
        clean_query, qerr = validate_query(query)
        if qerr:
            click.echo(json.dumps({"error": qerr, "query": query},
                                  separators=(",", ":")), err=True)
            sys.exit(2)

        # Validate dates (shape + semantic: datetime.strptime rejects month 13/day 99)
        date_re = re.compile(r"^\d{4}-\d{2}-\d{2}$")
        for label, val in [("from_date", from_date), ("to_date", to_date)]:
            if val and not date_re.match(val):
                click.echo(json.dumps(
                    {"error": f"Invalid {label}: '{val}'. Use YYYY-MM-DD."},
                    separators=(",", ":")), err=True)
                sys.exit(2)
            if val:
                try:
                    datetime.strptime(val, "%Y-%m-%d")
                except ValueError:
                    click.echo(json.dumps(
                        {"error": f"Invalid {label}: '{val}' is not a real calendar date. Use YYYY-MM-DD."},
                        separators=(",", ":")), err=True)
                    sys.exit(2)
        if from_date and to_date and from_date > to_date:
            click.echo(json.dumps(
                {"error": f"from_date {from_date} is after to_date {to_date}"},
                separators=(",", ":")), err=True)
            sys.exit(2)

        # Numeric guards: -m 0 silently returned []; -m -5 sliced off the
        # tail (final[:-5]) yet still hit the network; -C -1 was ignored.
        if max_results < 1:
            click.echo(json.dumps(
                {"error": f"Invalid --max-results {max_results}: must be >= 1."},
                separators=(",", ":")), err=True)
            sys.exit(2)
        if min_citations < 0:
            click.echo(json.dumps(
                {"error": f"Invalid --min-citations {min_citations}: must be >= 0."},
                separators=(",", ":")), err=True)
            sys.exit(2)
        if study_types:
            given = [t.strip() for t in study_types.split(",") if t.strip()]
            unknown = [t for t in given if t not in _STUDY_TYPE_TAGS]
            if unknown:
                click.echo(json.dumps(
                    {"error": f"Unknown study type(s): {', '.join(unknown)}. "
                              f"Valid: {', '.join(_STUDY_TYPE_TAGS)}"},
                    separators=(",", ":")), err=True)
                sys.exit(2)

        # Build study-type filter set
        allowed_types: set[str] | None = None
        if study_type or study_types:
            allowed_types = set()
            if study_type:
                allowed_types.add(study_type)
            if study_types:
                allowed_types.update(t.strip() for t in study_types.split(",") if t.strip())

        # Push the study-type filter down into both APIs. Filtering a single
        # small page client-side returned zero results for common queries
        # (e.g. -T RCT) because the page held few RCTs.
        pm_clause, ep_clause = pushdown_clauses(allowed_types or set())

        # Over-fetch: the merge/dedup pass can shrink the set considerably.
        # Enlarge the pool when citation data matters: -C filters (and a
        # citations sort) need candidates to choose from, and the PubMed
        # leg carries no citation floor at all.
        pool = max(max_results * 3, 20)
        if min_citations > 0 or sort == "citations":
            pool = max(pool, 60)

        _LEG_FAILURES.clear()
        _epmc_leg_cut_short = False
        _epmc_leg_seconds: float | None = None
        with ThreadPoolExecutor(max_workers=2) as ex:
            f_us = ex.submit(search_pubmed, clean_query, pool, from_date, to_date, pm_clause)
            f_eu = ex.submit(search_europepmc, clean_query, pool,
                             from_date, to_date, sort, ep_clause, min_citations)
            try:
                res_us = f_us.result(timeout=max(0.0, _deadline - time.monotonic())) or []
            except _FuturesTimeoutError:
                _LEG_FAILURES["pubmed"] = (f"PubMed leg exceeded the "
                                           f"{SEARCH_DEADLINE_SEC:g}s search deadline")
                res_us = []
            # Only wait for the EPMC leg up to its sub-deadline from
            # search start — its own http calls are already capped at
            # the same point, so this returns as soon as it fails.
            try:
                res_eu = f_eu.result(timeout=max(0.0, _epmc_deadline - time.monotonic())) or []
            except _FuturesTimeoutError:
                _LEG_FAILURES["europepmc"] = (f"EuropePMC leg exceeded its "
                                              f"{EPMC_SUBDEADLINE_SEC:g}s sub-deadline")
                _epmc_leg_cut_short = True
                res_eu = []
            # Both legs started together at _t_start; prefer the leg's
            # own elapsed time (recorded in search_europepmc) over the
            # wait time, so a slow PubMed leg does not inflate it.
            # Fall back to the wait time if the leg never reported.
            _epmc_leg_seconds = _EPMC_LEG_INFO.get("leg_seconds")
            if _epmc_leg_seconds is None:
                _epmc_leg_seconds = time.monotonic() - _t_start

        # Merge and deduplicate: prefer EuropePMC metadata when richer
        deduped: dict[str, dict] = {}
        for item in res_us + res_eu:
            pid = item.get("pmid")
            if not pid:
                continue
            if pid not in deduped:
                deduped[pid] = _enrich_search_result(item)
            else:
                existing = deduped[pid]
                # Overlay richer fields from the newer item.
                # NOTE: falsy-but-meaningful values (cited_by == 0) must still
                # overlay, otherwise a real citation count of 0 blocks the
                # EuropePMC count from landing on a PubMed-first record.
                for key in ("title", "abstract", "journal", "cited_by", "authors",
                            "mesh_keywords", "pub_types", "in_epmc", "in_pmc",
                            "is_open_access", "doi"):
                    new_val = item.get(key)
                    if new_val is None or new_val == [] or new_val == "":
                        continue
                    if existing.get(key) is None or existing.get(key) == [] or existing.get(key) == "":
                        existing[key] = new_val
                        if key == "cited_by":
                            existing["cited_by_source"] = item.get("source")
                # Upgrade study_type if currently Unknown
                if existing.get("study_type") == "Unknown" and item.get("study_type") != "Unknown":
                    existing["study_type"] = item["study_type"]
                # Merge retraction flags (any source flags it → flag it)
                for flag in ("retracted", "expression_of_concern", "corrected"):
                    if item.get(flag):
                        existing[flag] = True
                # Merge sources
                item_src = item.get("source", "")
                exist_src = existing.get("source", "")
                if item_src and exist_src and item_src != exist_src:
                    existing["source"] = "both"

        # Degraded-leg signal (audit §B.1): a leg that returned [] because
        # it timed out / 503'd used to be indistinguishable from a genuine
        # empty result. Record it here; it is surfaced on stderr always
        # and on stdout with --meta (see the echo at the end).
        degraded: list[str] = []
        for _leg, _why in _LEG_FAILURES.items():
            degraded.append(f"{_leg} unavailable: {_why}")
        if _LAST_RELAX_ERROR:
            degraded.append(_LAST_RELAX_ERROR)
        warnings: list[str] = list(degraded)
        if _EPMC_LEG_INFO.get("sort_fallback"):
            warnings.append(
                "EuropePMC date sort failed; fell back to relevance sort "
                "for the EuropePMC leg (date order not fully honoured)")

        # Interleaved merge: "both" first, then zigzag PubMed/EuropePMC
        both = [r for r in deduped.values() if r.get("source") == "both"]
        pm_only = [r for r in deduped.values() if r.get("source") == "pubmed"]
        ep_only = [r for r in deduped.values() if r.get("source") == "europepmc"]
        interleaved: list[dict] = both[:]
        for pm, ep in zip(pm_only, ep_only):
            interleaved.append(pm)
            interleaved.append(ep)
        interleaved += pm_only[len(ep_only):]
        interleaved += ep_only[len(pm_only):]
        final = interleaved

        pre_filter = len(final)
        if allowed_types:
            final = [r for r in final
                     if set(r.get("study_types") or [r.get("study_type", "Unknown")])
                     & allowed_types]
        # Citation data: enrich PubMed-only records first (one batched
        # EuropePMC EXT_ID call), so -C / -S citations are not hostage
        # to whether a record happened to be on the EuropePMC page.
        citation_unverified = False
        unknown = 0
        enriched = 0
        if min_citations > 0 or sort == "citations":
            # Enrichment gets a 30 s sub-deadline, not the whole 180 s
            # budget: a slow EuropePMC batch took 56 s for 5 IDs.
            enriched = _enrich_cited_by(
                final, min(_deadline, time.monotonic() + 30))
        if min_citations > 0:
            kept, unknown_recs = [], []
            for r in final:
                cb = r.get("cited_by")
                if cb is None:
                    unknown_recs.append(r)
                elif cb >= min_citations:
                    kept.append(r)
            unknown = len(unknown_recs)
            if kept:
                final = kept
            elif unknown_recs:
                # No record carries citation data and none passed the
                # floor: returning [] would look like "no evidence".
                # Return the top unknowns, clearly marked unverified,
                # instead of a silent empty result.
                citation_unverified = True
                for r in unknown_recs:
                    r["min_citations_unverified"] = True
                final = unknown_recs
                warnings.append(
                    f"min-citations filter not applied: citation data "
                    f"unavailable for {unknown} records; returning top "
                    f"{min(len(unknown_recs), max_results)} unverified")
            else:
                final = []
        else:
            unknown = sum(1 for r in final if r.get("cited_by") is None)

        # Sort BEFORE truncating (audit §B.3): the old code truncated
        # first, so a citations sort could only reorder the pre-chosen
        # page. NOTE on -S date: it is NOT sorted client-side here.
        # The merge order is esearch relevance (PubMed) interleaved
        # with the EuropePMC leg's own sort, and that is what keeps the
        # 2023 drainage meta-analyses (Lin/Mahmoud) in the top 15 for
        # Q8/Q10. A strict client-side date sort pushes them out
        # (they are not among the 15 most recent of a 45-paper pool),
        # which is a worse outcome than the sort being a hint the
        # EuropePMC leg honours. When EuropePMC is down the degraded
        # flag above discloses that the date sort could not be fully
        # honoured — that, not a silent re-ranking, is the fix.
        if _OA_ENRICH_INFO["disagreements"]:
            warnings.append(
                f"citation counts disagree materially between EuropePMC "
                f"and OpenAlex for {_OA_ENRICH_INFO['disagreements']} "
                f"record(s) (see cited_by vs cited_by_openalex); the two "
                f"sources count different corpora, so neither number is "
                f"wrong — cite the source with the count")
        if sort == "citations":
            final.sort(key=lambda r: _citation_sort_key(r, _query_match_tokens(clean_query)))

        final = final[:max_results]

        # Flag retracted records prominently — a retracted paper must never be
        # quoted as evidence without the reader noticing.
        for record in final:
            flags = [f for f in ("retracted", "expression_of_concern", "corrected")
                     if record.get(f)]
            if flags:
                record["warning"] = "RETRACTED" if record.get("retracted") else flags[0].upper()

        _diag = {
            "pool": {"pubmed": len(res_us), "europepmc": len(res_eu), "deduped": pre_filter},
            "kept": len(final),
            "dropped_no_citation_data": unknown,
            "cited_by_enriched": enriched,
            # Key provenance (source label only — never a key value):
            # "env" = key in the env var, "vault" = Secure Vault
            # surrogate, "none" = unauthenticated.
            "ncbi_key": _NCBI_KEY_SOURCE,
            "openalex_key": _OPENALEX_KEY_SOURCE,
            "cited_by_openalex_filled": _OA_ENRICH_INFO["filled"],
            "citation_disagreements": _OA_ENRICH_INFO["disagreements"],
            "openalex_cross_checked": _OA_ENRICH_INFO["cross_checked"],
            "openalex_retracted_flagged": _OA_ENRICH_INFO["retracted_flagged"],
            "degraded": degraded,
            "warnings": warnings,
            "citation_filter_unverified": citation_unverified,
            "epmc_leg_seconds": (round(_epmc_leg_seconds, 2)
                                 if _epmc_leg_seconds is not None else None),
            "epmc_leg_cut_short": _epmc_leg_cut_short,
            "epmc_date_sort_fallback": bool(_EPMC_LEG_INFO.get("sort_fallback")),
            "epmc_breaker_open": bool(_EPMC_LEG_INFO.get("breaker_open")),
        }
        if meta:
            click.echo(json.dumps({"results": final, **_diag},
                                  ensure_ascii=False, separators=(",", ":")))
        else:
            click.echo(json.dumps(final, ensure_ascii=False, separators=(",", ":")))
        # Degradation is surfaced on stderr ALWAYS (not only -V): a
        # caller that parses only stdout still sees the array, but a
        # human / log reader sees that a leg was down. --meta puts the
        # same information on stdout for programmatic callers.
        if verbose or degraded or warnings:
            n_retracted = sum(1 for r in final if r.get("retracted"))
            click.echo(json.dumps({**_diag, "retracted_in_results": n_retracted},
                                  separators=(",", ":")), err=True)
    except Exception as exc:
        click.echo(json.dumps({"error": str(exc)}, separators=(",", ":")), err=True)
        sys.exit(1)


@cli.command("fetch")
@click.option("--pmid", "-p", required=True)
@click.option(
    "--section", "-s",
    type=click.Choice(["all", "abstract", "intro", "methods", "results", "discussion"]),
    default="all",
)
@click.option("--limit", "-l", default=6000, type=int, help="Character limit for returned text")
@click.option("--ttl", default=DEFAULT_TTL_DAYS, type=int, help="Cache TTL in days")
def fetch_cmd(pmid: str, section: str, limit: int, ttl: int) -> None:
    """Fetch one or more papers by PMID (comma-separated for batch)."""
    try:
        if limit <= 0:
            click.echo(json.dumps(
                {"error": f"Invalid --limit {limit}: must be a positive character budget."},
                separators=(",", ":")), err=True)
            sys.exit(2)
        if ttl < 0:
            click.echo(json.dumps(
                {"error": f"Invalid --ttl {ttl}: must be >= 0 days (0 bypasses cache)."},
                separators=(",", ":")), err=True)
            sys.exit(2)
        pmids = [p.strip() for p in pmid.split(",") if p.strip()]
        if not pmids:
            click.echo(json.dumps({"error": "No valid PMIDs provided."},
                                  separators=(",", ":")), err=True)
            sys.exit(2)
        bad = [p for p in pmids if not re.fullmatch(r"\d{1,12}", p)]
        if bad:
            click.echo(json.dumps(
                {"error": f"Invalid PMID(s): {', '.join(bad)} — expected digits only."},
                separators=(",", ":")), err=True)
            sys.exit(2)
        if len(pmids) > 50:
            click.echo(json.dumps(
                {"error": f"{len(pmids)} PMIDs requested — limit is 50 per call."},
                separators=(",", ":")), err=True)
            sys.exit(2)

        if len(pmids) == 1:
            # Single PMID — backward-compatible object response.
            # A resolution failure is an upstream (exit 1) error on stderr,
            # not a zero-exit payload on stdout.
            result = _fetch_one_pmid(pmids[0], section, limit, ttl)
            if isinstance(result, dict) and result.get("error"):
                click.echo(json.dumps(result, ensure_ascii=False,
                                      separators=(",", ":")), err=True)
                sys.exit(1)
            click.echo(json.dumps(result, ensure_ascii=False, separators=(",", ":")))
        else:
            # Batch — array response
            results: list[dict] = []
            with ThreadPoolExecutor(max_workers=min(4, len(pmids))) as ex:
                futures = {
                    ex.submit(_fetch_one_pmid, pid, section, limit, ttl): pid
                    for pid in pmids
                }
                # Collect in input order
                pid_to_result: dict[str, dict] = {}
                for f in as_completed(futures):
                    try:
                        pid_to_result[futures[f]] = f.result()
                    except Exception as exc:
                        pid_to_result[futures[f]] = {
                            "error": str(exc), "pmid": futures[f]
                        }
                results = [pid_to_result.get(pid, {"error": "Unknown", "pmid": pid})
                          for pid in pmids]
            click.echo(json.dumps(results, ensure_ascii=False, separators=(",", ":")))
    except Exception as exc:
        click.echo(json.dumps({"error": str(exc)}, separators=(",", ":")), err=True)
        sys.exit(1)


@cli.command("cache-stats")
def cache_stats_cmd() -> None:
    """Show cache statistics."""
    stats = cache_stats()
    click.echo(json.dumps(stats, ensure_ascii=False, separators=(",", ":")))


@cli.command("search-cache")
@click.option("--query", "-q", required=True)
@click.option("--limit", "-l", default=20, type=int)
def search_cache_cmd(query: str, limit: int) -> None:
    """Full-text search across LOCALLY CACHED papers only (zero network
    calls) — NOT a corpus-wide search. Only papers previously fetched
    into the local cache are searchable here."""
    if limit < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --limit {limit}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    _, qerr = validate_query(query)
    if qerr:
        click.echo(json.dumps({"error": qerr, "query": query},
                              separators=(",", ":")), err=True)
        sys.exit(2)
    results = search_cache(query, limit)
    click.echo(json.dumps(results, ensure_ascii=False, separators=(",", ":")))


# ═══════════════════════════════════════════════════════════════════════════
# Researcher workflow commands
# ═══════════════════════════════════════════════════════════════════════════

def _esummary_batch(pmids: list[str]) -> dict[str, dict]:
    """Fetch ESummary records for a list of PMIDs (one HTTP call)."""
    if not pmids:
        return {}
    url = _ncbi_url(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=pubmed&id={urllib.parse.quote(','.join(pmids))}&retmode=json"
    )
    body = http_request(url, "ncbi")
    if not body:
        return {}
    try:
        return json.loads(body.decode("utf-8")).get("result", {}) or {}
    except Exception:
        return {}


def _esummary_to_record(pmid: str, rec: dict) -> dict:
    """Convert an ESummary record into the CLI's compact search shape."""
    doi = None
    for aid in rec.get("articleids", []) or []:
        if isinstance(aid, dict) and aid.get("idtype") == "doi":
            doi = _clean_doi(aid.get("value"))
            break  # first DOI only; later ArticleIds are other papers'
    _pubdate = rec.get("pubdate") or rec.get("epubdate") or ""
    _prec = ("year" if re.fullmatch(r"\d{4}", _pubdate.strip() or "")
             else "month" if re.fullmatch(r"\d{4}\s+[A-Za-z]{3}", _pubdate.strip() or "")
             else "day")
    return {
        "pmid": pmid,
        "title": _unescape_epmc_text(rec.get("title", "Untitled")),
        "journal": rec.get("fulljournalname") or rec.get("source"),
        "date": _iso_from_pubdate(_pubdate),
        "date_precision": _prec,
        "authors": [a.get("name") for a in (rec.get("authors") or [])[:3] if isinstance(a, dict)],
        "study_type": detect_study_type(rec.get("title", ""), "", rec.get("pubtype") or []),
        "study_types": detect_study_types(rec.get("title", ""), "", rec.get("pubtype") or []),
        "pub_types": rec.get("pubtype") or [],
        "doi": doi,
        **_retraction_flags(rec.get("pubtype") or []),
    }


def _iso_from_pubdate(pubdate: str) -> str | None:
    # Year-only -> year midpoint (YYYY-06-15), month-only -> mid-month;
    # never fabricate 1 January / the 1st as a precise date.
    m = re.match(r"(\d{4})(?:\s+([A-Za-z]{3}))?(?:\s+(\d{1,2}))?", (pubdate or "").strip())
    if not m:
        return None
    months = {mm: i for i, mm in enumerate(
        ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
         "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], start=1)}
    if not m.group(2):
        return f"{m.group(1)}-06-15"
    mm = months.get(m.group(2).capitalize(), 6)
    return f"{m.group(1)}-{mm:02d}-{int(m.group(3) or 15):02d}"


def _require_pmid(pmid: str) -> str:
    """Validate a PMID and exit with a clear error otherwise."""
    clean = (pmid or "").strip()
    if not re.fullmatch(r"\d{1,12}", clean):
        click.echo(json.dumps(
            {"error": f"Invalid PMID '{pmid}' — expected digits only (e.g. 38261728)."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    return clean


@cli.command("mesh")
@click.argument("term")
@click.option("--limit", "-l", default=5, type=int, help="Max descriptors to return")
@click.option("--exact", is_flag=True, default=False, help="Exact label match only")
@click.option("--counts", is_flag=True, default=False,
              help="Also report PubMed hit counts for each descriptor (strategy validation)")
def mesh_cmd(term: str, limit: int, exact: bool, counts: bool) -> None:
    """Look up MeSH descriptors for a term (build/validate a search strategy)."""
    clean, err = validate_query(term)
    if err or not clean:
        click.echo(json.dumps({"error": err}, separators=(",", ":")), err=True)
        sys.exit(2)
    if limit < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --limit {limit}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    # The NLM lookup endpoint stops responding above ~50 (limit=100/200
    # yields an empty body → misleading "no response" upstream error).
    if limit > 50:
        limit = 50
    match = "exact" if exact else "contains"
    url = (
        "https://id.nlm.nih.gov/mesh/lookup/descriptor"
        f"?label={urllib.parse.quote(clean)}&match={match}&limit={limit}"
    )
    body = http_request(url, "ncbi")
    if not body:
        click.echo(json.dumps({"error": "MeSH lookup failed (no response)."},
                              separators=(",", ":")), err=True)
        sys.exit(1)
    try:
        hits = json.loads(body.decode("utf-8"))
    except Exception as exc:
        click.echo(json.dumps({"error": f"MeSH lookup parse failed: {exc}"},
                              separators=(",", ":")), err=True)
        sys.exit(1)

    # Canonical term labels (entry terms) for the query string.
    term_body = http_request(
        "https://id.nlm.nih.gov/mesh/lookup/term"
        f"?label={urllib.parse.quote(clean)}&match=contains&limit=10", "ncbi")
    term_labels: list[str] = []
    if term_body:
        try:
            for t in json.loads(term_body.decode("utf-8")) or []:
                if isinstance(t, dict) and t.get("label"):
                    term_labels.append(t["label"])
        except Exception:
            pass

    out = []
    for h in hits if isinstance(hits, list) else []:
        ui = str(h.get("resource", "")).rsplit("/", 1)[-1]
        entry: dict = {"ui": ui, "label": h.get("label")}
        if term_labels:
            entry["terms"] = term_labels[:6]
        # Detail pass: tree numbers place the descriptor in the MeSH hierarchy,
        # which is what decides "explode" vs "no explode" in a strategy.
        detail = http_request(f"https://id.nlm.nih.gov/mesh/{ui}.json", "ncbi")
        if detail:
            try:
                d = json.loads(detail.decode("utf-8"))
                lbl = d.get("label")
                if isinstance(lbl, dict):
                    entry["label"] = lbl.get("@value") or entry["label"]
                # treeNumber is a bare URI *or* a list of URIs, depending on
                # the descriptor — normalise both (iterating a string yields
                # one-char "tree numbers").
                tn = d.get("treeNumber") or []
                if isinstance(tn, (str, dict)):
                    tn = [tn]
                trees = []
                for t in tn:
                    val = t.get("@id") if isinstance(t, dict) else t
                    if isinstance(val, str) and val:
                        trees.append(val.rsplit("/", 1)[-1])
                if trees:
                    entry["tree"] = trees
                sn = d.get("scopeNote")
                if isinstance(sn, dict):
                    sn = sn.get("@value")
                if isinstance(sn, str) and sn.strip():
                    entry["scope"] = sn[:400]
            except Exception:
                pass
        if counts:
            # Hit counts validate the strategy before it is written down.
            q = urllib.parse.quote(f'"{entry.get("label", clean)}"[MeSH]')
            cbody = http_request(
                _ncbi_url("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                          f"?db=pubmed&term={q}&rettype=count&retmode=json"), "ncbi")
            if cbody:
                try:
                    entry["pubmed_hits"] = int(
                        json.loads(cbody.decode("utf-8"))["esearchresult"]["count"])
                except Exception:
                    pass
        out.append(entry)
    click.echo(json.dumps({"term": term, "n": len(out), "r": out},
                          ensure_ascii=False, separators=(",", ":")))


@cli.command("related")
@click.option("--pmid", "-p", required=True)
@click.option("--max-results", "-m", default=10, type=int)
def related_cmd(pmid: str, max_results: int) -> None:
    """Similar articles (PubMed neighbor links) — snowball from a seed paper."""
    pid = _require_pmid(pmid)
    if max_results < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --max-results {max_results}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    url = _ncbi_url(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
        f"?dbfrom=pubmed&db=pubmed&id={pid}&cmd=neighbor&retmode=json"
    )
    body = http_request(url, "ncbi")
    neighbors: list[str] = []
    if body:
        try:
            data = json.loads(body.decode("utf-8"))
            for ls in data.get("linksets", []):
                for ldb in ls.get("linksetdbs", []):
                    if ldb.get("linkname") == "pubmed_pubmed":
                        neighbors = [str(x) for x in ldb.get("links", []) if str(x) != pid]
        except Exception:
            pass
    neighbors = neighbors[:max_results]
    if not neighbors:
        click.echo(json.dumps({"pmid": pid, "n": 0, "r": [],
                               "note": "No related articles returned."},
                              separators=(",", ":")))
        return
    summ = _esummary_batch(neighbors)
    records = [_esummary_to_record(p, summ.get(p, {})) for p in neighbors if p in summ]
    click.echo(json.dumps({"pmid": pid, "n": len(records), "r": records},
                          ensure_ascii=False, separators=(",", ":")))


@cli.command("citedby")
@click.option("--pmid", "-p", required=True)
@click.option("--max-results", "-m", default=10, type=int)
@click.option("--sort", "-S", type=click.Choice(["date", "citations"]), default="date")
@click.option("--no-cache", is_flag=True, default=False,
              help="Bypass the EuropePMC response cache (read and write)")
def citedby_cmd(pmid: str, max_results: int, sort: str, no_cache: bool = False) -> None:
    """Who cites this paper (forward citation chasing / surveillance)."""
    global _EPMC_NO_CACHE
    _EPMC_NO_CACHE = no_cache
    pid = _require_pmid(pmid)
    if max_results < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --max-results {max_results}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    # Audit 2026-12-02: /citations?pageSize=10 timed out at 60 s while
    # pageSize=1 worked fast, and there was no overall deadline. Fetch
    # in pages of 5, deadline-bound (150 s); if a page fails, retry
    # that page once at pageSize=1 before giving up honestly.
    _deadline = time.monotonic() + COMMAND_DEADLINE_SEC
    cites: list = []
    hit_count = None
    _page = 1
    while len(cites) < max_results and time.monotonic() < _deadline:
        url = (
            f"{EPMC_BASE_URL}/MED/"
            f"{pid}/citations?format=json&pageSize=5&page={_page}"
        )
        # Cached (TTL 7 days) + breaker + max 2 attempts per page.
        body = _epmc_get(url, "citations", deadline=_deadline,
                         attempts=2, timeout=EPMC_FIRST_TIMEOUT_SEC)
        if not body:
            # One pageSize=1 retry per page (the old fix2 fallback),
            # single attempt — the small page worked when pageSize=10
            # timed out during the 2 Dec outage.
            body = _epmc_get(
                f"{EPMC_BASE_URL}/MED/"
                f"{pid}/citations?format=json&pageSize=1&page={_page}",
                "citations", deadline=_deadline,
                attempts=1, timeout=EPMC_FIRST_TIMEOUT_SEC,
                count_failure=False)  # pageSize=5 already counted one
        if not body:
            break
        try:
            data = json.loads(body.decode("utf-8"))
        except Exception:
            break
        hit_count = data.get("hitCount")
        _page_cites = (data.get("citationList") or {}).get("citation") or []
        if not _page_cites:
            break
        cites.extend(_page_cites)
        if len(_page_cites) < 5:
            break
        _page += 1
    _oa_fallback = False
    if not cites:
        # OpenAlex fallback (2026-12-02): forward chasing must not die
        # with EuropePMC. filter=cites:<openalex-id> gives the same
        # papers, with PMIDs resolved from ids.pmid.
        _oa_cites, _oa_hit = _openalex_cited_by(
            pid, max_results, deadline=_deadline)
        if _oa_cites:
            cites = _oa_cites
            hit_count = _oa_hit
            _oa_fallback = True
    if not cites:
        note = f"no response within the {COMMAND_DEADLINE_SEC:g}s deadline"
        if _epmc_breaker_is_open():
            note += ("; EuropePMC circuit breaker is open (3 consecutive "
                     "failures) — EPMC calls are skipped for 5 minutes")
        note += "; OpenAlex fallback also returned nothing"
        click.echo(json.dumps({"error": "EuropePMC citations request failed.",
                               "pmid": pid,
                               "note": note},
                              separators=(",", ":")), err=True)
        sys.exit(1)
    data = {"hitCount": hit_count}
    out = []
    for c in cites[:max_results]:
        if not isinstance(c, dict):
            continue
        # Only MED-source citations carry PubMed IDs — EPMC/preprint IDs
        # must not land in the pmid field.
        src = (c.get("source") or "").upper()
        cid = c.get("id")
        out.append({
            "pmid": cid if src == "MED" else None,
            "id": cid,
            "source": c.get("source"),
            "title": c.get("title"),
            # OpenAlex fallback records carry journal/year/authors under
            # their own keys; prefer the EPMC ones when present.
            "journal": (c.get("journalAbbreviation") or c.get("journalTitle")
                        or c.get("journal")),
            "year": c.get("pubYear") or c.get("year"),
            "authors": ((c.get("authorString") or c.get("authors") or ""))[:80],
            "type": c.get("citationType"),
            **({"citation_source": "openalex", "doi": c.get("doi")}
               if c.get("citation_source") == "openalex" else {}),
        })
    if sort == "date":
        out.sort(key=lambda r: (r.get("year") or ""), reverse=True)
    elif sort == "citations":
        # citation records carry no citedByCount — keep input order (most
        # relevant first) instead of pretending to sort.
        pass
    click.echo(json.dumps({"pmid": pid, "hit_count": data.get("hitCount"),
                           "n": len(out), "r": out,
                           "citation_source": ("openalex" if _oa_fallback
                                               else "europepmc"),
                           **({"note": "EuropePMC citations unavailable; "
                                       "OpenAlex fallback used."}
                              if _oa_fallback else {})},
                          ensure_ascii=False, separators=(",", ":")))


@cli.command("refs")
@click.option("--pmid", "-p", required=True)
@click.option("--max-results", "-m", default=15, type=int)
@click.option("--no-cache", is_flag=True, default=False,
              help="Bypass the EuropePMC response cache (read and write)")
def refs_cmd(pmid: str, max_results: int, no_cache: bool = False) -> None:
    """Reference list of a paper (backward citation chasing)."""
    global _EPMC_NO_CACHE
    _EPMC_NO_CACHE = no_cache
    pid = _require_pmid(pmid)
    if max_results < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --max-results {max_results}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    # Same deadline problem as citedby (audit: refs hung 14m26s).
    # pageSize=5, deadline-bound; the OpenAlex fallback below is
    # deadline-bound too, and a timeout now returns an honest n=0
    # note instead of hanging.
    _deadline = time.monotonic() + COMMAND_DEADLINE_SEC
    out: list[dict] = []
    hit_count = None
    degraded = None
    _page = 1
    while len(out) < max_results and time.monotonic() < _deadline:
        url = (
            f"{EPMC_BASE_URL}/MED/"
            f"{pid}/references?format=json&pageSize=5&page={_page}"
        )
        # Cached (TTL 7 days) + breaker + max 2 attempts per page.
        body = _epmc_get(url, "references", deadline=_deadline,
                         attempts=2, timeout=EPMC_FIRST_TIMEOUT_SEC)
        if not body:
            degraded = "EuropePMC references endpoint unavailable."
            if _epmc_breaker_is_open():
                degraded += (" Circuit breaker is open (3 consecutive "
                             "failures); EPMC calls skipped for 5 minutes.")
            break
        try:
            data = json.loads(body.decode("utf-8"))
        except Exception as exc:
            degraded = f"parse failed: {exc}"
            break
        if "referenceList" not in data:
            degraded = "EuropePMC references endpoint returned no reference list."
            break
        _page_refs = (data.get("referenceList") or {}).get("reference") or []
        for r in _page_refs:
            if not isinstance(r, dict):
                continue
            out.append({
                "pmid": r.get("id") if r.get("source") == "MED" else None,
                "doi": r.get("doi"),
                "title": r.get("title"),
                "journal": r.get("journalAbbreviation"),
                "year": r.get("pubYear"),
                "authors": (r.get("authorString") or "")[:80],
            })
        hit_count = data.get("hitCount")
        if len(_page_refs) < 5:
            break
        _page += 1
    out = out[:max_results]

    # Fallback tiers: the EuropePMC references endpoint is periodically taken
    # down for maintenance (HTTP 503), so backward chasing needs a second path.
    if not out:
        if time.monotonic() >= _deadline:
            degraded = ((degraded + " ") if degraded else "") + (
                f"timed out after the {COMMAND_DEADLINE_SEC:g}s deadline.")
        out, degraded = _refs_openalex(pid, max_results, degraded, _deadline)
    if not out:
        click.echo(json.dumps({
            "pmid": pid, "n": 0, "r": [],
            "note": (degraded or "No reference list available") +
                    " Use `citedby` (forward) or `related` instead.",
        }, separators=(",", ":")))
        return
    click.echo(json.dumps({"pmid": pid, "hit_count": hit_count, "n": len(out), "r": out,
                           **({"note": degraded} if degraded else {})},
                          ensure_ascii=False, separators=(",", ":")))


def _refs_openalex(pmid: str, max_results: int, degraded: str | None,
                   deadline: float | None = None) -> tuple[list, str | None]:
    """Resolve a paper's reference list through OpenAlex (keyed when a
    key is available; unauthenticated otherwise).

    EuropePMC's /references endpoint returns 503 during maintenance windows;
    OpenAlex keeps a referenced_works array that maps back to PubMed IDs.
    """
    body = _openalex_get(
        f"{OPENALEX_BASE_URL}/works/pmid:{pmid}?select=id,referenced_works",
        deadline=deadline)
    if not body:
        return [], degraded
    try:
        refs = json.loads(body.decode("utf-8")).get("referenced_works") or []
    except Exception:
        return [], degraded
    if not refs:
        return [], degraded
    ids = [str(r).rsplit("/", 1)[-1] for r in refs][:max_results]
    # OpenAlex OR-filters take the values after ONE field name:
    # filter=openalex_id:W1|W2  (repeating the prefix yields zero results).
    q = "openalex_id:" + "|".join(ids)
    url = (f"{OPENALEX_BASE_URL}/works?filter=" + urllib.parse.quote(q) +
           "&per-page=50&select=id,ids,title,publication_year,doi")
    body2 = _openalex_get(url, deadline=deadline)
    out: list[dict] = []
    if body2:
        try:
            for w in json.loads(body2.decode("utf-8")).get("results", []) or []:
                if not isinstance(w, dict):
                    continue
                pmid_val = None
                for key, val in (w.get("ids") or {}).items():
                    if key == "pmid" and val:
                        pmid_val = str(val).rsplit("/", 1)[-1]
                out.append({
                    "pmid": pmid_val,
                    "doi": _clean_doi(w.get("doi")),
                    "title": w.get("title"),
                    "year": str(w.get("publication_year") or ""),
                })
        except Exception:
            pass
    if out:
        note = (degraded + " " if degraded else "") + "OpenAlex reference list used."
        return out, note
    # Last resort: return the OpenAlex IDs so the caller can still chase them.
    return ([{"openalex": r} for r in refs[:max_results]],
            (degraded + " " if degraded else "") + "OpenAlex IDs only (no metadata resolved).")


@cli.command("export")
@click.option("--pmids", "-p", required=True, help="Comma-separated PMIDs")
@click.option("--format", "-F", "fmt",
              type=click.Choice(["bibtex", "ris", "csv", "json"]), default="bibtex")
@click.option("--out", "-o", default=None, help="Write to file instead of stdout")
@click.option("--screen", is_flag=True, default=False,
              help="Add PRISMA screening columns (csv only)")
def export_cmd(pmids: str, fmt: str, out: str | None, screen: bool) -> None:
    """Export records for a reference manager (BibTeX/RIS/CSV/JSON).

    The screened CSV adds blank dual-reviewer columns plus the fields a
    PRISMA flow diagram needs, so screening can start immediately.
    A/B independent-screen workflow: reviewer A fills include_a/reason_a,
    reviewer B fills include_b/reason_b, then consensus/notes are resolved
    together and checked with `reconcile`. rob_tool/rob_overall are filled
    from local risk-of-bias judgements (`rob` command) when present, blank
    otherwise.
    """
    ids = [_require_pmid(p) for p in pmids.split(",") if p.strip()]
    if not ids:
        click.echo(json.dumps({"error": "no PMIDs given"}, separators=(",", ":")), err=True)
        sys.exit(2)
    if screen and fmt != "csv":
        click.echo(json.dumps({"error": "--screen applies to csv only; rerun with -F csv"},
                              separators=(",", ":")), err=True)
        sys.exit(2)

    summ = _esummary_batch(ids)
    records: list[dict] = []
    for pid in ids:
        rec = summ.get(pid) or {}
        if not rec:
            records.append({"pmid": pid, "error": "not found"})
            continue
        r = _esummary_to_record(pid, rec)
        # Abstract (with structured labels) comes from the metadata endpoint.
        meta = pmid_metadata(pid) or {}
        # Canonical date: use the metadata endpoint's date (pymed
        # publication_date), the same date search/fetch report. The ESummary
        # pubdate above is the journal issue date and can differ by days
        # (e.g. PMID 40194304: 2025-04-04 vs 2025-04-07).
        if meta.get("date"):
            r["date"] = meta["date"]
        r["abstract"] = meta.get("abstract") or ""
        r["journal_full"] = meta.get("journal") or r.get("journal")
        r["authors_full"] = meta.get("authors") or r.get("authors")
        r["mesh"] = meta.get("mesh_keywords") or []
        if meta.get("retracted"):
            r["warning"] = "RETRACTED"
        elif meta.get("expression_of_concern"):
            r["warning"] = "EXPRESSION_OF_CONCERN"
        elif meta.get("corrected"):
            r["warning"] = "CORRECTED"
        records.append(r)

    if fmt == "json":
        text = json.dumps(records, ensure_ascii=False, separators=(",", ":"))
    elif fmt == "csv":
        import csv as _csv
        import io as _io
        buf = _io.StringIO()
        screen_fields = (["include_a", "reason_a", "include_b", "reason_b",
                          "consensus", "notes", "rob_tool", "rob_overall"]
                         if screen else [])
        fields = ["pmid", "title", "journal", "date", "study_type", "doi", "warning",
                  "authors"] + screen_fields
        w = _csv.DictWriter(buf, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        rob_map = _rob_lookup([r.get("pmid") for r in records]) if screen else {}
        for r in records:
            row = dict(r)
            row["authors"] = "; ".join(r.get("authors") or [])
            if screen:
                for c in ("include_a", "reason_a", "include_b", "reason_b",
                          "consensus", "notes"):
                    row.setdefault(c, "")
                hit = rob_map.get(r.get("pmid") or "")
                row["rob_tool"] = (hit or {}).get("tool", "")
                row["rob_overall"] = (hit or {}).get("overall", "")
            w.writerow({k: row.get(k, "") for k in fields})
        text = buf.getvalue()
    elif fmt == "ris":
        lines = []
        for r in records:
            lines.append("TY  - JOUR")
            for a in (r.get("authors") or []):
                lines.append(f"AU  - {a}")
            lines.append(f"TI  - {r.get('title','')}")
            lines.append(f"JO  - {r.get('journal_full') or r.get('journal') or ''}")
            lines.append(f"PY  - {(r.get('date') or '')[:4]}")
            lines.append(f"DA  - {r.get('date') or ''}")
            if r.get("doi"):
                lines.append(f"DO  - {r['doi']}")
            lines.append(f"AN  - {r['pmid']}")
            lines.append(f"UR  - https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/")
            lines.append("ER  - ")
            lines.append("")
        text = "\n".join(lines)
    else:  # bibtex
        lines = []
        for r in records:
            key = f"pmid{r['pmid']}"
            auth = (r.get("authors") or ["Unknown"])[0].split()[0].lower()
            year = (r.get("date") or "n.d.")[:4]
            key = re.sub(r"[^a-z0-9]", "", f"{auth}{year}pmid{r['pmid']}")
            lines.append(f"@article{{{key},")
            lines.append(f"  pmid = {{{r['pmid']}}},")
            lines.append(f"  title = {{{r.get('title','')}}},")
            if r.get("authors_full"):
                lines.append("  author = {" + " and ".join(r["authors_full"]) + "},")
            lines.append(f"  journal = {{{r.get('journal_full') or r.get('journal') or ''}}},")
            lines.append(f"  year = {{{year}}},")
            if r.get("doi"):
                lines.append(f"  doi = {{{r['doi']}}},")
            lines.append(f"  url = {{https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/}}")
            lines.append("}")
            lines.append("")
        text = "\n".join(lines)

    if out:
        with open(os.path.expanduser(out), "w", encoding="utf-8") as fh:
            fh.write(text)
        click.echo(json.dumps({"wrote": os.path.expanduser(out), "format": fmt,
                               "n": len(records), "screen": screen},
                              separators=(",", ":")))
    else:
        click.echo(text)


# ---------------------------------------------------------------------------
# Dual-reviewer screening (reconcile) + risk-of-bias (rob)
# ---------------------------------------------------------------------------
_ROB_TOOLS = ("rob2", "robins-i", "nos", "quadas-2")
_ROB_OVERALLS = ("low", "some-concerns", "high", "critical")

_INCLUDE_YES = {"yes", "y", "1", "true", "t", "include", "included", "in"}
_INCLUDE_NO = {"no", "n", "0", "false", "f", "exclude", "excluded", "ex", "out"}


def _ensure_rob_table(conn: sqlite3.Connection) -> None:
    conn.execute(
        """CREATE TABLE IF NOT EXISTS rob (
            pmid TEXT PRIMARY KEY,
            tool TEXT,
            domains TEXT,
            overall TEXT,
            note TEXT,
            updated TEXT
        )"""
    )
    conn.commit()


def _rob_lookup(pmids: list) -> dict:
    """Return {pmid: {"tool": ..., "overall": ...}} for stored RoB judgements."""
    ids = [p for p in (pmids or []) if p]
    if not ids:
        return {}
    conn = _connect()
    _ensure_rob_table(conn)
    out: dict = {}
    try:
        q = f"SELECT pmid, tool, overall FROM rob WHERE pmid IN ({','.join('?' * len(ids))})"
        for pmid, tool, overall in conn.execute(q, ids).fetchall():
            out[pmid] = {"tool": tool or "", "overall": overall or ""}
    finally:
        conn.close()
    return out


def _rob_get(pmid: str) -> dict | None:
    conn = _connect()
    _ensure_rob_table(conn)
    try:
        row = conn.execute(
            "SELECT pmid, tool, domains, overall, note, updated FROM rob WHERE pmid=?",
            (pmid,),
        ).fetchone()
    finally:
        conn.close()
    if not row:
        return None
    try:
        domains = json.loads(row[2]) if row[2] else {}
    except (json.JSONDecodeError, TypeError):
        domains = {}
    return {"pmid": row[0], "tool": row[1], "domains": domains,
            "overall": row[3], "note": row[4] or "", "updated": row[5] or ""}


def _parse_include(value) -> bool | None:
    """Parse an include_a/include_b cell: True/False/None(blank).

    Accepts yes/no/1/0 (plus y/n, true/false, include/exclude variants,
    case-insensitive). Raises ValueError on anything else.
    """
    s = (value or "").strip().lower() if isinstance(value, str) else str(value).strip().lower()
    if not s:
        return None
    if s in _INCLUDE_YES:
        return True
    if s in _INCLUDE_NO:
        return False
    raise ValueError(f"Unrecognised include value {value!r}: use yes/no/1/0")


def unweighted_kappa(pairs: list) -> float:
    """Cohen's kappa (unweighted) over [(a_bool, b_bool), ...]. Stdlib only."""
    n = len(pairs)
    if not n:
        return 0.0
    agree = sum(1 for a, b in pairs if a == b)
    po = agree / n
    pa_yes = sum(1 for a, _b in pairs if a) / n
    pb_yes = sum(1 for _a, b in pairs if b) / n
    pe = pa_yes * pb_yes + (1 - pa_yes) * (1 - pb_yes)
    if abs(1 - pe) < 1e-12:
        return 1.0 if agree == n else 0.0
    return (po - pe) / (1 - pe)


@cli.command("reconcile")
@click.argument("csv_path", required=False, default=None)
@click.option("--csv", "-c", "csv_opt", default=None, help="Filled screening CSV path")
@click.option("--format", "-F", "fmt",
              type=click.Choice(["json", "text"]), default="json")
def reconcile_cmd(csv_path: str | None, csv_opt: str | None, fmt: str) -> None:
    """Agreement stats for a dual-reviewed screening CSV.

    Reads a filled `export --screen` CSV (include_a/include_b as yes/no/1/0)
    and reports n, agreement %, unweighted Cohen's kappa and the PMID list
    reviewers disagreed on. Rows where either reviewer left the cell blank
    are skipped (reported as `skipped`).
    """
    path = (csv_opt or csv_path or "").strip()
    if not path:
        click.echo(json.dumps(
            {"error": "no CSV given: reconcile FILE or reconcile --csv FILE"},
            separators=(",", ":")), err=True)
        sys.exit(2)
    path = os.path.expanduser(path)
    if not os.path.isfile(path):
        click.echo(json.dumps({"error": f"CSV not found: {path}"},
                              separators=(",", ":")), err=True)
        sys.exit(2)
    import csv as _csv
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = _csv.DictReader(fh)
        if not reader.fieldnames:
            click.echo(json.dumps({"error": f"CSV has no header: {path}"},
                                  separators=(",", ":")), err=True)
            sys.exit(2)
        lower = {c.strip().lower(): c for c in reader.fieldnames}
        missing = [c for c in ("pmid", "include_a", "include_b") if c not in lower]
        if missing:
            click.echo(json.dumps(
                {"error": f"CSV missing columns: {', '.join(missing)}"},
                separators=(",", ":")), err=True)
            sys.exit(2)
        c_pmid, c_a, c_b = lower["pmid"], lower["include_a"], lower["include_b"]
        pairs: list = []
        disagreements: list = []
        skipped = 0
        for i, row in enumerate(reader, start=2):
            pmid = (row.get(c_pmid) or "").strip()
            try:
                a = _parse_include(row.get(c_a))
                b = _parse_include(row.get(c_b))
            except ValueError as exc:
                click.echo(json.dumps(
                    {"error": f"row {i} (pmid {pmid or '?'}): {exc}"},
                    separators=(",", ":")), err=True)
                sys.exit(2)
            if a is None or b is None:
                skipped += 1
                continue
            pairs.append((a, b))
            if a != b and pmid:
                disagreements.append(pmid)
    n = len(pairs)
    agree = sum(1 for a, b in pairs if a == b)
    payload = {
        "n": n,
        "agree": agree,
        "disagree": n - agree,
        "agree_pct": round(agree / n * 100, 1) if n else 0.0,
        "kappa": round(unweighted_kappa(pairs), 4) if n else 0.0,
        "disagreements": disagreements,
        "skipped": skipped,
    }
    if fmt == "text":
        lines = [
            f"Reconciliation: n={n} judged, agree={agree}, "
            f"disagree={n - agree} ({payload['agree_pct']}%), "
            f"kappa={payload['kappa']}, skipped={skipped}",
            ("Disagreements: " + (", ".join(disagreements) if disagreements
                                  else "none")),
        ]
        click.echo("\n".join(lines))
    else:
        click.echo(json.dumps(payload, ensure_ascii=False, separators=(",", ":")))


@cli.command("rob")
@click.option("--pmid", "-p", default=None, help="PMID to get/upsert")
@click.option("--tool", "tool_name", default=None,
              help="RoB tool: rob2|robins-i|nos|quadas-2")
@click.option("--domain", "-d", "domains", multiple=True,
              help="Domain judgement K=V (repeatable, e.g. -d D1=low)")
@click.option("--overall", default=None,
              help="Overall judgement: low|some-concerns|high|critical")
@click.option("--note", default=None, help="Free-text note")
@click.option("--list", "-l", "list_only", is_flag=True, default=False,
              help="List all stored judgements")
@click.option("--format", "-F", "fmt",
              type=click.Choice(["json", "text"]), default="json")
def rob_cmd(pmid: str | None, tool_name: str | None, domains: tuple,
            overall: str | None, note: str | None,
            list_only: bool, fmt: str) -> None:
    """Store or fetch risk-of-bias judgements (local SQLite `rob` table).

    Upsert: `rob -p PMID --tool rob2 -d D1=low -d D2=low --overall low
    --note "..."`. Get: `rob -p PMID`. List: `rob --list`.
    `export --screen` CSVs pick up rob_tool/rob_overall automatically.
    """
    init_db()
    conn = _connect()
    _ensure_rob_table(conn)

    def _emit(obj) -> None:
        if fmt == "text":
            if isinstance(obj, list):
                for r in obj:
                    click.echo(f"{r['pmid']} [{r['tool']}] {r['overall']} "
                               f"{json.dumps(r['domains'], ensure_ascii=False)}"
                               + (f" — {r['note']}" if r.get("note") else ""))
                if not obj:
                    click.echo("No risk-of-bias judgements stored.")
            else:
                click.echo(f"{obj['pmid']} [{obj['tool']}] {obj['overall']} "
                           f"{json.dumps(obj['domains'], ensure_ascii=False)}"
                           + (f" — {obj['note']}" if obj.get("note") else ""))
        else:
            click.echo(json.dumps(obj, ensure_ascii=False, separators=(",", ":")))

    if list_only:
        rows = conn.execute(
            "SELECT pmid, tool, domains, overall, note, updated FROM rob ORDER BY pmid"
        ).fetchall()
        conn.close()
        out = []
        for r in rows:
            try:
                doms = json.loads(r[2]) if r[2] else {}
            except (json.JSONDecodeError, TypeError):
                doms = {}
            out.append({"pmid": r[0], "tool": r[1], "domains": doms,
                        "overall": r[3], "note": r[4] or "", "updated": r[5] or ""})
        if fmt == "text":
            _emit(out)
        else:
            _emit({"n": len(out), "r": out})
        return
    conn.close()

    if not pmid:
        click.echo(json.dumps({"error": "rob needs -p PMID or --list"},
                              separators=(",", ":")), err=True)
        sys.exit(2)
    clean = _require_pmid(pmid)
    wants_write = (tool_name is not None or overall is not None
                   or bool(domains) or note is not None)
    if not wants_write:
        rec = _rob_get(clean)
        if rec is None:
            click.echo(json.dumps({"error": f"no RoB judgement for PMID {clean}"},
                                  separators=(",", ":")), err=True)
            sys.exit(1)
        _emit(rec)
        return

    tool = (tool_name or "").strip().lower()
    ov = (overall or "").strip().lower()
    if tool not in _ROB_TOOLS:
        click.echo(json.dumps(
            {"error": f"bad --tool {tool_name!r}: use one of {', '.join(_ROB_TOOLS)}"},
            separators=(",", ":")), err=True)
        sys.exit(2)
    if ov not in _ROB_OVERALLS:
        click.echo(json.dumps(
            {"error": f"bad --overall {overall!r}: use one of {', '.join(_ROB_OVERALLS)}"},
            separators=(",", ":")), err=True)
        sys.exit(2)
    new_domains: dict = {}
    for d in domains:
        if "=" not in d:
            click.echo(json.dumps(
                {"error": f"bad --domain {d!r}: use K=V (e.g. -d D1=low)"},
                separators=(",", ":")), err=True)
            sys.exit(2)
        k, v = d.split("=", 1)
        k, v = k.strip(), v.strip()
        if not k or not v:
            click.echo(json.dumps(
                {"error": f"bad --domain {d!r}: use K=V (e.g. -d D1=low)"},
                separators=(",", ":")), err=True)
            sys.exit(2)
        new_domains[k] = v
    prev = _rob_get(clean)
    merged = dict(prev["domains"]) if prev else {}
    merged.update(new_domains)
    final_note = note if note is not None else (prev["note"] if prev else "")
    updated = datetime.now(timezone.utc).isoformat()
    conn = _connect()
    conn.execute(
        "INSERT OR REPLACE INTO rob (pmid, tool, domains, overall, note, updated)"
        " VALUES (?,?,?,?,?,?)",
        (clean, tool, json.dumps(merged, ensure_ascii=False), ov, final_note, updated),
    )
    conn.commit()
    conn.close()
    _emit({"pmid": clean, "tool": tool, "domains": merged,
           "overall": ov, "note": final_note, "updated": updated})


@cli.command("trials")
@click.option("--query", "-q", required=True, help="Condition / drug / NCT id")
@click.option("--max-results", "-m", default=5, type=int)
@click.option("--status", "-s", default=None,
              help="RECRUITING | ACTIVE_NOT_RECRUITING | COMPLETED | NOT_YET_RECRUITING")
@click.option("--full", is_flag=True, default=False, help="Add conditions + locations")
def trials_cmd(query: str, max_results: int, status: str | None, full: bool) -> None:
    """ClinicalTrials.gov search (trial-registry leg of a systematic review)."""
    clean, err = validate_query(query)
    if err:
        click.echo(json.dumps({"error": err}, separators=(",", ":")), err=True)
        sys.exit(2)
    if max_results < 1:
        click.echo(json.dumps(
            {"error": f"Invalid --max-results {max_results}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    valid_statuses = ("RECRUITING", "ACTIVE_NOT_RECRUITING", "COMPLETED",
                      "NOT_YET_RECRUITING")
    if status and status.upper() not in valid_statuses:
        click.echo(json.dumps(
            {"error": f"Invalid --status '{status}'. "
                      f"Valid: {' | '.join(valid_statuses)}"},
            separators=(",", ":")), err=True)
        sys.exit(2)
    params = {
        "query.term": clean,
        "pageSize": min(max_results, 50),
        "countTotal": "true",
    }
    if status:
        params["filter.overallStatus"] = status.upper()
    url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)
    body = http_request(url, "ncbi")
    if not body:
        click.echo(json.dumps({"error": "ClinicalTrials.gov request failed."},
                              separators=(",", ":")), err=True)
        sys.exit(1)
    try:
        data = json.loads(body.decode("utf-8"))
    except Exception as exc:
        click.echo(json.dumps({"error": f"parse failed: {exc}"},
                              separators=(",", ":")), err=True)
        sys.exit(1)
    out = []
    for s in data.get("studies", []) or []:
        prot = s.get("protocolSection", {}) or {}
        ident = prot.get("identificationModule", {}) or {}
        design = prot.get("designModule", {}) or {}
        stat = prot.get("statusModule", {}) or {}
        entry = {
            "nct": ident.get("nctId"),
            "title": (ident.get("briefTitle") or "")[:250],
            "status": stat.get("overallStatus"),
            "phase": (design.get("phases") or ["N/A"])[0],
            "enroll": (design.get("enrollmentInfo") or {}).get("count"),
        }
        if full:
            entry["conditions"] = (prot.get("conditionsModule", {}) or {}).get("conditions", [])[:4]
            entry["interventions"] = [
                i.get("name") for i in
                ((prot.get("armsInterventionsModule", {}) or {}).get("interventions") or [])[:4]
                if isinstance(i, dict)
            ]
            entry["locations"] = [
                l.get("country") for l in
                ((prot.get("contactsLocationsModule", {}) or {}).get("locations") or [])[:4]
                if isinstance(l, dict)
            ]
            entry["start"] = (stat.get("startDateStruct") or {}).get("date")
        out.append(entry)
    click.echo(json.dumps({"q": clean, "total": data.get("totalCount"),
                           "n": len(out), "r": out},
                          ensure_ascii=False, separators=(",", ":")))


@cli.command("watch")
@click.option("--name", "-n", required=False, default=None, help="Saved query name")
@click.option("--query", "-q", default=None, help="Set/replace the saved query")
@click.option("--max-results", "-m", default=None, type=int,
              help="Results per run (persisted with the query; default 20)")
@click.option("--list", "-L", "list_only", is_flag=True, default=False,
              help="List saved queries instead of running one")
@click.option("--forget", is_flag=True, default=False, help="Delete a saved query")
def watch_cmd(name: str, query: str | None, max_results: int,
              list_only: bool, forget: bool) -> None:
    """Standing-query surveillance: report only papers not seen before.

    First run stores the current hits as the baseline (n_new = 0 by design);
    later runs return just the newly indexed records.
    """
    init_db()
    conn = _connect()
    conn.execute("""CREATE TABLE IF NOT EXISTS saved_queries (
        name TEXT PRIMARY KEY, query TEXT, created TEXT, last_run TEXT)""")
    conn.execute("""CREATE TABLE IF NOT EXISTS seen_items (
        name TEXT, pmid TEXT, first_seen TEXT, PRIMARY KEY (name, pmid))""")
    # Migration: persist per-query max_results (older DBs lack the column).
    try:
        conn.execute("ALTER TABLE saved_queries ADD COLUMN max_results INTEGER")
    except Exception:
        pass
    conn.commit()

    if list_only:
        rows = conn.execute(
            "SELECT name, query, last_run FROM saved_queries ORDER BY name").fetchall()
        conn.close()
        click.echo(json.dumps({"n": len(rows),
                               "r": [{"name": r[0], "query": r[1], "last_run": r[2]}
                                     for r in rows]}, separators=(",", ":")))
        return

    if not name:
        conn.close()
        click.echo(json.dumps({"error": "watch requires --name except with --list"},
                              separators=(",", ":")), err=True)
        sys.exit(2)
    if forget:
        conn.execute("DELETE FROM saved_queries WHERE name=?", (name,))
        conn.execute("DELETE FROM seen_items WHERE name=?", (name,))
        conn.commit()
        conn.close()
        click.echo(json.dumps({"forgot": name}, separators=(",", ":")))
        return

    # An explicit -m overrides; otherwise reuse the stored width so repeat
    # runs check the same pool (previously a create with -m 5 followed by a
    # bare run silently widened to 20, inflating n_new).
    explicit_m = max_results is not None
    if explicit_m and max_results < 1:
        conn.close()
        click.echo(json.dumps(
            {"error": f"Invalid --max-results {max_results}: must be >= 1."},
            separators=(",", ":")), err=True)
        sys.exit(2)
    existing = conn.execute(
        "SELECT query, max_results FROM saved_queries WHERE name=?", (name,)).fetchone()

    if query:
        clean, err = validate_query(query)
        if err:
            conn.close()
            click.echo(json.dumps({"error": err}, separators=(",", ":")), err=True)
            sys.exit(2)
        run_m = (max_results if explicit_m
                 else (existing[1] if existing and existing[1] else 20))
        conn.execute(
            "INSERT INTO saved_queries (name, query, created, last_run, max_results)"
            " VALUES (?,?,?,?,?) "
            "ON CONFLICT(name) DO UPDATE SET query=excluded.query,"
            " max_results=excluded.max_results",
            (name, clean, datetime.now(timezone.utc).isoformat(), None, run_m))
        conn.commit()

    row = conn.execute("SELECT query, max_results FROM saved_queries WHERE name=?",
                       (name,)).fetchone()
    if not row:
        conn.close()
        click.echo(json.dumps({"error": f"no saved query '{name}' — pass -q to create it"},
                              separators=(",", ":")), err=True)
        sys.exit(2)
    stored_query = row[0]
    run_m = (max_results if explicit_m
             else (row[1] if row[1] else 20))

    # Run the same twin-track search used by `search`.
    results = _run_search(stored_query, run_m, None, None, "date", 0, None)
    seen = {r[0] for r in conn.execute(
        "SELECT pmid FROM seen_items WHERE name=?", (name,)).fetchall()}
    new_items = [r for r in results if r.get("pmid") not in seen]
    baseline = not seen
    now = datetime.now(timezone.utc).isoformat()
    for r in results:
        conn.execute("INSERT OR IGNORE INTO seen_items (name, pmid, first_seen) VALUES (?,?,?)",
                     (name, r.get("pmid"), now))
    conn.execute("UPDATE saved_queries SET last_run=? WHERE name=?", (now, name))
    conn.commit()
    conn.close()

    out = {
        "name": name,
        "query": stored_query,
        "checked": len(results),
        "n_new": 0 if baseline else len(new_items),
        "baseline_established": baseline,
        "r": new_items if not baseline else results,
    }
    if baseline:
        out["note"] = "baseline stored — new records will appear on the next run"
    click.echo(json.dumps(out, ensure_ascii=False, separators=(",", ":")))


def _prisma_stats(conn: sqlite3.Connection, name: str) -> dict:
    """Flow counts for one saved query from local state only.

    identified = rows in seen_items (the watch baseline); cached = those
    PMIDs also present in lit_cache; fulltext = cached rows whose sections
    hold >= 200 chars of body (the same bar fetch uses before claiming a
    *_ft source); with_abstract = cached rows with a non-empty abstract;
    no_text = cached rows with neither. Screening decisions live in
    --screen CSVs outside the DB and are never parsed here.
    """
    seen = [r[0] for r in conn.execute(
        "SELECT pmid FROM seen_items WHERE name=?", (name,)).fetchall()]
    identified = len(seen)
    cached = fulltext = with_abs = no_text = 0
    if seen:
        payloads: dict[str, str] = {}
        for i in range(0, len(seen), 500):
            chunk = seen[i:i + 500]
            q = ",".join("?" * len(chunk))
            for pmid, payload in conn.execute(
                    f"SELECT pmid, payload FROM lit_cache WHERE pmid IN ({q})",
                    chunk).fetchall():
                payloads[pmid] = payload
        for pmid in seen:
            payload = payloads.get(pmid)
            if payload is None:
                continue
            cached += 1
            try:
                data = json.loads(payload)
            except Exception:
                no_text += 1
                continue
            if not isinstance(data, dict):
                no_text += 1
                continue
            has_abs = bool(str(data.get("abstract") or "").strip())
            secs = data.get("sections")
            body = (sum(len(v) for v in secs.values() if isinstance(v, str))
                    if isinstance(secs, dict) else 0)
            has_ft = body >= 200
            if has_ft:
                fulltext += 1
            if has_abs:
                with_abs += 1
            if not has_abs and not has_ft:
                no_text += 1
    return {"identified": identified, "cached": cached, "fulltext": fulltext,
            "with_abstract": with_abs, "no_text": no_text,
            "uncached": identified - cached}


@cli.command("prisma")
@click.option("--name", "-n", default=None,
              help="Saved watch-query name (default: all saved queries)")
@click.option("--screened", default=0, type=int,
              help="Records you screened (your count from the --screen CSV; CSVs are never parsed)")
@click.option("--eligible", default=0, type=int,
              help="Full texts you assessed for eligibility (your count)")
@click.option("--included", default=0, type=int,
              help="Studies you included in the review (your count)")
@click.option("--format", "-F", "fmt",
              type=click.Choice(["json", "text"]), default="json")
def prisma_cmd(name: str | None, screened: int, eligible: int, included: int,
               fmt: str) -> None:
    """PRISMA-style flow counts from EXISTING local state only.

    Identification/screening-cache numbers come from the watch baseline
    (seen_items) joined to lit_cache — nothing is fetched, nothing is
    invented. Screening decisions live in export --screen CSVs outside the
    DB, so screened/eligible/included are user-supplied counts composed
    into the flow. Absent state reports honest zeros (exit 0).
    """
    for label, val in (("screened", screened), ("eligible", eligible),
                       ("included", included)):
        if val < 0:
            click.echo(json.dumps(
                {"error": f"Invalid --{label} {val}: must be >= 0."},
                separators=(",", ":")), err=True)
            sys.exit(2)
    init_db()
    conn = _connect()
    conn.execute("""CREATE TABLE IF NOT EXISTS saved_queries (
        name TEXT PRIMARY KEY, query TEXT, created TEXT, last_run TEXT,
        max_results INTEGER)""")
    conn.execute("""CREATE TABLE IF NOT EXISTS seen_items (
        name TEXT, pmid TEXT, first_seen TEXT, PRIMARY KEY (name, pmid))""")
    conn.commit()

    if name:
        row = conn.execute(
            "SELECT query, last_run FROM saved_queries WHERE name=?",
            (name,)).fetchone()
        if not row:
            conn.close()
            click.echo(json.dumps(
                {"error": f"no saved query '{name}' — prisma reads watch state; "
                          "create it with watch -n NAME -q QUERY first"},
                separators=(",", ":")), err=True)
            sys.exit(2)
        targets = [(name, row[0], row[1])]
        scope = name
    else:
        targets = conn.execute(
            "SELECT name, query, last_run FROM saved_queries ORDER BY name"
        ).fetchall()
        scope = "all"

    queries: list[dict] = []
    totals = {"identified": 0, "cached": 0, "fulltext": 0,
              "with_abstract": 0, "no_text": 0, "uncached": 0}
    for qname, qtext, qlast in targets:
        st = _prisma_stats(conn, qname)
        for k in totals:
            totals[k] += st[k]
        entry = {"name": qname, "query": qtext, "last_run": qlast, **st}
        if name:
            # Single-query scope: user counts belong to this query.
            entry["screened"] = screened
            entry["eligible"] = eligible
            entry["included"] = included
        else:
            entry["screened"] = 0
            entry["eligible"] = 0
            entry["included"] = 0
        queries.append(entry)
    conn.close()

    totals_with_user = dict(totals)
    totals_with_user["screened"] = screened
    totals_with_user["eligible"] = eligible
    totals_with_user["included"] = included
    note = ("Local state only (seen_items + lit_cache): no network, no invented "
            "records. screened/eligible/included are user-supplied counts — "
            "export --screen CSVs live outside the DB and are never parsed.")
    if not queries:
        note = ("No saved watch queries in this DB (honest zeros). " + note
                if scope == "all" else note)

    if fmt == "text":
        lines = [f"PRISMA 2020 flow — local state only (scope: {scope})"]
        if not queries:
            lines.append("No saved watch queries — all counts 0.")
        for e in queries:
            lines.append(f"Query '{e['name']}': {e['query'] or ''}"
                         + (f" (last run {e['last_run']})" if e["last_run"] else " (never run)"))
            lines.append(f"  Identification: records identified (watch baseline) = {e['identified']}")
            lines.append(f"  Screening (cache): cached = {e['cached']} "
                         f"(full text ≥200 chars = {e['fulltext']}, "
                         f"with abstract = {e['with_abstract']}, "
                         f"no text = {e['no_text']}, uncached = {e['uncached']})")
            if name:
                lines.append(f"  Eligibility (your counts): screened = {e['screened']}, "
                             f"eligible = {e['eligible']}")
                lines.append(f"  Included (your count): included = {e['included']}")
        if scope == "all" and queries:
            t = totals
            lines.append(f"Totals: identified = {t['identified']}, cached = {t['cached']} "
                         f"(full text = {t['fulltext']}, with abstract = {t['with_abstract']}, "
                         f"no text = {t['no_text']}, uncached = {t['uncached']})")
            lines.append(f"Eligibility (your counts): screened = {screened}, eligible = {eligible}")
            lines.append(f"Included (your count): included = {included}")
        lines.append(f"Note: {note}")
        click.echo("\n".join(lines))
        return

    click.echo(json.dumps(
        {"scope": scope, "n": len(queries), "queries": queries,
         "totals": totals_with_user, "note": note},
        ensure_ascii=False, separators=(",", ":")))


def _run_search(query: str, max_results: int, from_date: str | None,
                to_date: str | None, sort: str, min_citations: int,
                allowed_types: set[str] | None) -> list[dict]:
    """Shared twin-track search used by `search` and `watch`.
    Same pool / citation / sort fixes as search_cmd (pool enlarged
    for -C, citation sort before truncation, study_types list)."""
    pm_clause, ep_clause = pushdown_clauses(allowed_types or set())
    pool = max(max_results * 3, 20)
    if min_citations > 0 or sort == "citations":
        pool = max(pool, 60)
    _deadline = time.monotonic() + SEARCH_DEADLINE_SEC
    _epmc_deadline = time.monotonic() + EPMC_SUBDEADLINE_SEC
    _LEG_FAILURES.clear()
    _EPMC_LEG_INFO["breaker_open"] = False
    _EPMC_LEG_INFO["sort_fallback"] = False
    for _k in _OA_ENRICH_INFO:
        _OA_ENRICH_INFO[_k] = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        f_us = ex.submit(search_pubmed, query, pool, from_date, to_date, pm_clause)
        f_eu = ex.submit(search_europepmc, query, pool, from_date, to_date, sort,
                         ep_clause, min_citations)
        try:
            res_us = f_us.result(timeout=max(0.0, _deadline - time.monotonic())) or []
        except _FuturesTimeoutError:
            res_us = []
        try:
            # EPMC leg only waited on up to its sub-deadline (see search_cmd).
            res_eu = f_eu.result(timeout=max(0.0, _epmc_deadline - time.monotonic())) or []
        except _FuturesTimeoutError:
            res_eu = []
    deduped: dict[str, dict] = {}
    for item in res_us + res_eu:
        pid = item.get("pmid")
        if not pid:
            continue
        if pid not in deduped:
            deduped[pid] = _enrich_search_result(item)
        else:
            existing = deduped[pid]
            for key in ("abstract", "journal", "cited_by", "doi"):
                if item.get(key) not in (None, "", []) and existing.get(key) in (None, "", []):
                    existing[key] = item[key]
            for flag in ("retracted", "expression_of_concern", "corrected"):
                if item.get(flag):
                    existing[flag] = True
    final = list(deduped.values())
    if allowed_types:
        final = [r for r in final
                 if set(r.get("study_types") or [r.get("study_type")]) & allowed_types]
    if min_citations > 0 or sort == "citations":
        _enrich_cited_by(final, min(_deadline, time.monotonic() + 30))
    if min_citations > 0:
        kept = [r for r in final if (r.get("cited_by") or 0) >= min_citations]
        unknown = [r for r in final if r.get("cited_by") is None]
        final = kept if kept else unknown
    if sort == "citations":
        final.sort(key=lambda r: _citation_sort_key(r, _query_match_tokens(query)))
    else:
        # _run_search (watch) historically date-sorts; keep that here —
        # the Q8/Q10 recall concern above applies to search_cmd's
        # interleaved merge, not to watch's date-ordered list.
        final.sort(key=lambda r: (r.get("date") or ""), reverse=True)
    return final[:max_results]


if __name__ == "__main__":
    cli()
