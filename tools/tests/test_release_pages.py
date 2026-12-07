"""Release notices retain history and count the datasets actually listed."""
import importlib.util
import json
from pathlib import Path
import sys

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import build_site_numbers as numbers


def test_espei_rows_override_stale_summaries():
    # Synthetic counts deliberately disagree with the explicit dataset list.
    index = {'totals': {'datasets': 99, 'values': 99, 'by_folder': {'experimental': {}},
                       'phase_constraints': {'folders': {'derived/invariant-brackets': {'datasets': 99, 'points': 99}}}},
             'datasets': [{'folder': 'experimental', 'n_values': 2},
                          {'folder': 'derived/invariant-brackets', 'n_values': 3}]}
    assert numbers.espei_counts(index) == {
        'espei_datasets': '1', 'espei_values': '2', 'espei_constraint_datasets': '1',
        'espei_constraint_points': '3', 'espei_datasets_all': '2', 'espei_values_all': '5'}


def test_release_url_preserves_october_root():
    # Load the pure URL helper without requiring the optional Markdown renderer.
    import ast
    tree = ast.parse((TOOLS / 'build_release_pages.py').read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'release_data_url')
    scope = {}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), 'release-url', 'exec'), scope)
    assert scope['release_data_url']('2026.10') == 'https://data.orchid-project.org/'
    assert scope['release_data_url']('2026.10.1') == 'https://data.orchid-project.org/v2026.10.1/'


def test_existing_archived_notice_is_not_rebuilt(tmp_path, monkeypatch):
    # The actual main loop must skip an existing archive before reading release inputs.
    import types
    fake_markdown = types.ModuleType('markdown')
    monkeypatch.setitem(sys.modules, 'markdown', fake_markdown)
    spec = importlib.util.spec_from_file_location('release_pages_test', TOOLS / 'build_release_pages.py')
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    for version in ['2026.10', '2026.10.1']:
        (tmp_path / ('v' + version + '.extra.json')).write_text(json.dumps({'released': 'fixture'}))
    old = tmp_path / 'v2026.10' / 'index.html'
    old.parent.mkdir()
    old.write_bytes(b'archived notice, exact bytes')
    calls = []
    def notice(version, *args, **kwargs):
        calls.append(version)
        assert version == '2026.10.1'
        return 'current notice', {'released': 'fixture'}
    monkeypatch.setattr(builder, 'REL', tmp_path)
    monkeypatch.setattr(builder, 'notice_body', notice)
    monkeypatch.setattr(builder, 'page_shell', lambda *a, **k: a[2])
    monkeypatch.setattr(sys, 'argv', ['builder', '--data-repo', str(tmp_path)])
    builder.main()
    assert old.read_bytes() == b'archived notice, exact bytes'
    assert calls == ['2026.10.1', '2026.10.1']
