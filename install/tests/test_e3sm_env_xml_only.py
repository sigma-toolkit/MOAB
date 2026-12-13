#!/usr/bin/env python3
"""scripts/e3sm_env.py must work from a bare config_machines.xml (--e3sm-xml).

Regression: when the lazily-fetched query_machine_env tool broke against
CIME (get_default_MPIlib() got an unexpected keyword 'attributes'), the
installer could not fall back to the bundled helper without an E3SM checkout.
"""
import os
import subprocess
import sys
import tempfile
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
HELPER = os.path.join(os.path.dirname(HERE), "scripts", "e3sm_env.py")

XML = textwrap.dedent("""\
    <?xml version="1.0"?>
    <config_machines version="2.0">
      <machine MACH="testbox">
        <COMPILERS>gnu</COMPILERS>
        <MPILIBS>mpich</MPILIBS>
        <environment_variables>
          <env name="HDF5_ROOT">/opt/hdf5</env>
        </environment_variables>
      </machine>
    </config_machines>
    """)


def run(*args):
    return subprocess.run([sys.executable, HELPER, *args],
                          capture_output=True, text=True)


def test_xml_only():
    with tempfile.TemporaryDirectory() as d:
        xml = os.path.join(d, "config_machines.xml")
        with open(xml, "w") as f:
            f.write(XML)
        r = run("--e3sm-xml", xml, "--machine", "testbox", "--compiler", "gnu")
        assert r.returncode == 0, r.stderr
        assert "HDF5_ROOT" in r.stdout and "/opt/hdf5" in r.stdout
        r = run("--e3sm-xml", xml, "--machine", "nope", "--compiler", "gnu")
        assert r.returncode == 2


def test_requires_a_source():
    r = run("--machine", "testbox", "--compiler", "gnu")
    assert r.returncode == 2 and "--e3sm-root or --e3sm-xml" in r.stderr


if __name__ == "__main__":
    test_xml_only(); test_requires_a_source(); print("ok")
