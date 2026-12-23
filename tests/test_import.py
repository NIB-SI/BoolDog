'''
Test what importing booldog shows and changes, in a new Python process.
'''
import subprocess
import sys
import tempfile
import unittest


def _run(code):
    '''Run code in a new process, without cached bytecode for pyboolnet, so
    that it is compiled again. Returns what is written to stderr.'''
    with tempfile.TemporaryDirectory() as cache:
        # dependencies that are slow to compile are imported first
        code = ("import sys, scipy.integrate, scipy.signal, networkx\n"
                "import matplotlib.pyplot\n"
                f"sys.pycache_prefix = {cache!r}\n" + code)
        return subprocess.run([sys.executable, "-c", code], cwd=cache,
                              capture_output=True, text=True,
                              check=True).stderr


class TestImport(unittest.TestCase):

    def test_no_pyboolnet_syntax_warning(self):
        '''The SyntaxWarning of pyboolnet is not shown (#38).'''
        self.assertNotIn("SyntaxWarning", _run("import booldog"))


if __name__ == '__main__':
    unittest.main()
