from pathlib import Path
from tempfile import TemporaryDirectory

from gseapy.utils import mkdirs


def test_output_directory_collision():
    with TemporaryDirectory() as root:
        directory = Path(root) / "results"
        mkdirs(directory)
        mkdirs(directory)
        path = directory / "output.txt"
        path.touch()
        try:
            mkdirs(path)
        except FileExistsError:
            pass
        else:
            raise AssertionError("A file cannot be used as an output directory")
