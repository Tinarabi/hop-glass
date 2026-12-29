import json
import re
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).parent


class Report(unittest.TestCase):
    def test_numbers_follow_from_results(self):
        done = subprocess.run([sys.executable, 'report/quoted.py', '--check'], cwd=HERE, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)

    def test_headline_numbers(self):
        saved = json.loads((HERE/'report/numbers.json').read_text())['numbers']
        for name in ('README.md', 'report/report.md', 'report/summary.md'):
            text = (HERE/name).read_text()
            for key in ('exchange plain', 'exchange heavy'):
                self.assertIn(saved[key]['text'].split(', ')[0], text)
            self.assertIn(saved['inside']['text'], text)

    def test_links_and_figures(self):
        for path in (HERE/'README.md', HERE/'article.md', *(HERE/'report').glob('*.md')):
            for link in re.findall(r'\]\(([^)#]+)\)', path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(), f'{path.name}: {link}')

    def test_article_figures_share_a_table(self):
        shown = ''.join((HERE/name).read_text() for name in ('article.md', 'README.md', 'report/summary.md'))
        for path in (HERE/'report/figures').glob('a[0-9]*.svg'):
            name = path.stem[1:]
            self.assertTrue((HERE/f'report/data/{name}.csv').exists() or (HERE/f'report/figures/{name}.excalidraw').exists(), path.name)
            self.assertIn(path.stem, shown)


if __name__ == '__main__':
    unittest.main()
