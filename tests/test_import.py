'''
Test what importing booldog shows and changes, in a new Python process.
'''
import subprocess
import sys
import tempfile
import unittest


def _run(code):
    '''Run code in a new process. Returns what is written to stdout and
    stderr.'''
    with tempfile.TemporaryDirectory() as cwd:
        return subprocess.run([sys.executable, "-c", code], cwd=cwd,
                              stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True,
                              check=True).stdout


class TestImport(unittest.TestCase):

    def test_no_pyboolnet_syntax_warning(self):
        '''The SyntaxWarning of pyboolnet is not shown (#38).'''
        with tempfile.TemporaryDirectory() as cache:
            # Without cached bytecode, pyboolnet is compiled again.
            # Dependencies that are slow to compile are imported first.
            output = _run("import sys, scipy.integrate, scipy.signal\n"
                          "import networkx, matplotlib.pyplot\n"
                          f"sys.pycache_prefix = {cache!r}\n"
                          "import booldog")
        self.assertNotIn("SyntaxWarning", output)

    def test_quiet_by_default(self):
        '''Importing and simulating shows nothing, but warnings are shown.'''
        simulate = (
            "import booldog\n"
            "m = booldog.BoolDogModel.from_bnet('A, !A')\n"
            "event = {'time': 1, 'node': 'A', 'value': 1, 'duration': 1}\n"
            "m.continuous_simulation(node_events=event, t_max=3)\n")
        self.assertEqual(_run(simulate), "")
        self.assertIn("no steady states",
                      _run("import booldog\n"
                           "booldog.logger.warning('no steady states')"))

    def test_quiet_without_graphviz(self):
        '''pyboolnet warns about optional programs that are missing.'''
        without = "import shutil\nshutil.which = lambda *a, **k: None\n"
        self.assertIn("dot not found", _run(without + "import pyboolnet"))
        self.assertEqual(_run(without + "import booldog"), "")

    def test_set_log_level(self):
        '''Messages are shown once, also after changing the level again.'''
        output = _run("import booldog\n"
                   "booldog.set_log_level('INFO')\n"
                   "booldog.set_log_level('debug')\n"
                   "booldog.logger.debug('message')")
        self.assertEqual(output, "DEBUG booldog: message\n")

    def test_root_logger_is_unchanged(self):
        '''pyboolnet configures the root logger, importing booldog does
        not.'''
        output = _run("import logging\n"
                      "import booldog\n"
                      "print(logging.getLogger().handlers,"
                      " logging.getLogger().level == logging.WARNING)")
        self.assertEqual(output, "[] True\n")

    def test_set_log_level_uses_existing_configuration(self):
        '''No second handler is added if logging is already configured.'''
        output = _run("import logging, booldog\n"
                   "logging.basicConfig(format='root %(message)s')\n"
                   "booldog.set_log_level('INFO')\n"
                   "booldog.logger.info('message')")
        self.assertEqual(output, "root message\n")


if __name__ == '__main__':
    unittest.main()
