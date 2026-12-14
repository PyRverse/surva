"""Failure cases for the installed-distribution checks, without network access."""

import pytest
from check_distributions import check_contents, expected_files
from installed import check_install


@pytest.mark.parametrize("wheel", [True, False])
def test_archive_requires_original_notice(wheel):
    expected = expected_files(wheel)
    name = next(key for key in expected if key.endswith("/NOTICE.md"))
    notice = expected[name]
    check_contents({name: notice.read_bytes()}, {name: notice})
    with pytest.raises(ValueError, match="Missing files.*NOTICE"):
        check_contents({}, {name: notice})
    with pytest.raises(ValueError, match="differs"):
        check_contents({name: b"truncated"}, {name: notice})


def test_archive_rejects_extra_data():
    with pytest.raises(ValueError, match="unexpected files.*private.csv"):
        check_contents({"private.csv": b""}, {})


@pytest.mark.parametrize("prefix", [b"/" + b"Users/", b"/" + b"home/", b"C:" + b"\\Users\\"])
def test_archive_rejects_local_paths(prefix):
    with pytest.raises(ValueError, match="Machine-specific path"):
        check_contents({"METADATA": b"file:" + prefix + b"someone"}, {"METADATA": None})


def test_import_must_come_from_clean_environment(tmp_path):
    checkout = tmp_path / "checkout"
    site = tmp_path / "env" / "site-packages"
    check_install(site / "surva/__init__.py", checkout, site)
    with pytest.raises(RuntimeError, match="clean environment"):
        check_install(checkout / "src/surva/__init__.py", checkout, site)
    with pytest.raises(RuntimeError, match="clean environment"):
        check_install(tmp_path / "other/surva/__init__.py", checkout, site)
