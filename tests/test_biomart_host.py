"""Tests for how ``Biomart`` picks the host it sends queries to.

These tests do not touch the network: ``requests`` calls are replaced by fakes.
"""

import gseapy.biomart as biomart_module
from gseapy import Biomart

REGISTRY_XML = (
    "\n<MartRegistry>\n"
    '<MartURLLocation database="ensembl_mart_116" default="1" '
    'displayName="Ensembl Genes 116" host="jun2026.archive.ensembl.org" '
    'name="ENSEMBL_MART_ENSEMBL" path="/biomart/martservice" port="443" '
    'serverVirtualSchema="default" visible="1" />\n'
    "</MartRegistry>\n"
)


class FakeResponse:
    def __init__(self, url, text, status_code=200):
        self.url = url
        self.text = text
        self.status_code = status_code

    @property
    def ok(self):
        return self.status_code < 400


def fake_redirecting_get(url, *args, **kwargs):
    # www.ensembl.org answers BioMart requests with "308 Permanent Redirect"
    # to the archive host; requests follows it and reports the final URL.
    if "www.ensembl.org" in url:
        url = url.replace("www.ensembl.org", "jun2026.archive.ensembl.org")
    return FakeResponse(url, REGISTRY_XML)


class FakeSession:
    def __init__(self):
        self.posted = []

    def post(self, url, data=None, **kwargs):
        self.posted.append(url)
        if "jun2026.archive.ensembl.org" not in url:
            # The new www.ensembl.org site only allows GET on this path.
            return FakeResponse(url, '{"detail":"Method Not Allowed"}', 405)
        return FakeResponse(url, "ENSG00000100297\tMCM5\n")

    def get(self, url, **kwargs):
        return self.post(url)


def test_host_follows_registry_redirect(monkeypatch):
    monkeypatch.setattr(biomart_module.requests, "get", fake_redirecting_get)
    bm = Biomart(host="www.ensembl.org")
    assert bm.host == "jun2026.archive.ensembl.org"
    assert bm.header.startswith("https://jun2026.archive.ensembl.org/biomart/martservice?query=")


def test_query_is_sent_to_redirected_host(monkeypatch):
    monkeypatch.setattr(biomart_module.requests, "get", fake_redirecting_get)
    session = FakeSession()
    monkeypatch.setattr(biomart_module, "retry", lambda num=5: session)
    bm = Biomart(host="www.ensembl.org")
    df = bm.query(
        dataset="hsapiens_gene_ensembl",
        attributes=["ensembl_gene_id", "external_gene_name"],
        filters={"external_gene_name": ["MCM5"]},
    )
    assert session.posted == ["https://jun2026.archive.ensembl.org/biomart/martservice"]
    assert df is not None
    assert df.loc[0, "external_gene_name"] == "MCM5"


def test_host_unchanged_without_redirect(monkeypatch):
    def fake_get(url, *args, **kwargs):
        return FakeResponse(url, REGISTRY_XML)

    monkeypatch.setattr(biomart_module.requests, "get", fake_get)
    bm = Biomart(host="useast.ensembl.org")
    assert bm.host == "useast.ensembl.org"


def test_host_keeps_path_prefix_without_redirect(monkeypatch):
    def fake_get(url, *args, **kwargs):
        return FakeResponse(url, REGISTRY_XML)

    monkeypatch.setattr(biomart_module.requests, "get", fake_get)
    bm = Biomart(host="mart.example.org/prefix")
    assert bm.host == "mart.example.org/prefix"
