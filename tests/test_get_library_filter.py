import pytest

import gseapy as gp


@pytest.fixture
def gmt(tmp_path):
    path = tmp_path / "sets.gmt"
    path.write_text("big\tna\tg1\tg2\tg3\nsmall\tna\tg1\n")
    return str(path)


@pytest.mark.parametrize("gene_list", [None, ["g1", "g2", "g3", "g4"]])
def test_get_library_keeps_half_of_the_sets(gmt, gene_list):
    res = gp.get_library(gmt, min_size=2, gene_list=gene_list)
    assert list(res) == ["big"]


def test_get_library_raises_when_no_set_passes(gmt):
    with pytest.raises(Exception, match="No gene sets passed"):
        gp.get_library(gmt, min_size=10)
