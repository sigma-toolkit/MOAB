#!/usr/bin/env python3
"""scripts/e3sm_env.py must work from a bare config_machines.xml (--e3sm-xml).

Regression: when the lazily-fetched query_machine_env tool broke against
CIME (get_default_MPIlib() got an unexpected keyword 'attributes'), the
installer could not fall back to the bundled helper without an E3SM checkout.

Also covers CIME's leading-'!' attribute negation (compiler="!nvidia"),
which E3SM uses on Perlmutter to load craype-accel-host.

Runs under pytest or directly (python3 test_e3sm_env_xml_only.py). Uses
unittest assertions so the checks stay active under python -O.
"""
import os
import subprocess  # nosec B404 -- runs this repository's own helper script
import sys
import tempfile
import textwrap
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
HELPER = os.path.join(os.path.dirname(HERE), "scripts", "e3sm_env.py")

XML = textwrap.dedent("""\
    <?xml version="1.0"?>
    <config_machines version="2.0">
      <machine MACH="testbox">
        <COMPILERS>gnu,nvidia</COMPILERS>
        <MPILIBS>mpich</MPILIBS>
        <module_system type="module">
          <init_path lang="sh">/usr/share/lmod/lmod/init/sh</init_path>
          <cmd_path lang="sh">module</cmd_path>
          <modules compiler="!nvidia">
            <command name="load">craype-accel-host</command>
          </modules>
        </module_system>
        <environment_variables>
          <env name="HDF5_ROOT">/opt/hdf5</env>
        </environment_variables>
        <environment_variables compiler="!gnu">
          <env name="NOT_GNU_ONLY">yes</env>
        </environment_variables>
      </machine>
    </config_machines>
    """)


def run(*args):
    # Fixed argv list (no shell); the executable is this interpreter.
    return subprocess.run([sys.executable, HELPER, *args],  # nosec B603
                          capture_output=True, text=True, check=False)


class E3smEnvXmlOnly(unittest.TestCase):
    def setUp(self):
        self._dir = tempfile.TemporaryDirectory()
        self.xml = os.path.join(self._dir.name, "config_machines.xml")
        with open(self.xml, "w", encoding="utf-8") as f:
            f.write(XML)

    def tearDown(self):
        self._dir.cleanup()

    def test_xml_only(self):
        r = run("--e3sm-xml", self.xml, "--machine", "testbox", "--compiler", "gnu")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("HDF5_ROOT", r.stdout)
        self.assertIn("/opt/hdf5", r.stdout)
        r = run("--e3sm-xml", self.xml, "--machine", "nope", "--compiler", "gnu")
        self.assertEqual(r.returncode, 2)

    def test_requires_a_source(self):
        r = run("--machine", "testbox", "--compiler", "gnu")
        self.assertEqual(r.returncode, 2)
        self.assertIn("--e3sm-root or --e3sm-xml", r.stderr)

    def test_negated_attributes(self):
        r = run("--e3sm-xml", self.xml, "--machine", "testbox", "--compiler", "gnu")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("craype-accel-host", r.stdout)
        self.assertNotIn("NOT_GNU_ONLY", r.stdout)
        r = run("--e3sm-xml", self.xml, "--machine", "testbox", "--compiler", "nvidia")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertNotIn("craype-accel-host", r.stdout)
        self.assertIn("NOT_GNU_ONLY", r.stdout)


if __name__ == "__main__":
    unittest.main()
