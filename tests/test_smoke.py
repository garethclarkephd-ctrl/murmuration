"""Smoke tests verifying the workbench package installs and imports cleanly."""

import workbench


def test_workbench_package_imports() -> None:
    assert isinstance(workbench.__version__, str)
    assert len(workbench.__version__.strip()) > 0
