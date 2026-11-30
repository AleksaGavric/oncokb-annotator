"""Exercise the CLI, files and HTTP requests without an OncoKB token."""

import csv
import json
import runpy
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest
import requests

import AnnotatorCore as core


TUMOR_TYPES = [
    {'code': 'LUAD', 'name': 'Lung Adenocarcinoma', 'mainType': 'Non-Small Cell Lung Cancer'},
    {'code': 'BRCA', 'name': 'Invasive Breast Carcinoma', 'mainType': 'Breast Cancer'},
    {'code': 'MDS/MPN', 'name': 'Myelodysplastic/Myeloproliferative Neoplasms',
     'mainType': 'Myeloid Neoplasm'},
    {'code': 'ICPN', 'name': 'Intracholecystic Papillary Neoplasm', 'mainType': 'Biliary Cancer'},
    {'code': 'IPN', 'name': 'Intraductal Papillary Neoplasm of the Bile Duct', 'mainType': 'Biliary Cancer'},
    {'code': 'MBLNWS', 'name': 'Medulloblastoma, Non-WNT, Non-SHH', 'mainType': 'Embryonal Tumor'},
    {'code': 'PANEC', 'name': 'Pancreatic Neuroendocrine Carcinoma', 'mainType': 'Pancreatic Cancer'},
]

FORMATS = {
    'maf': ('MafAnnotator.py', [], ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'HGVSp_Short'],
            ['BRAF', 'S1', 'p.V600E']),
    'cna': ('CnaAnnotator.py', ['-f', 'individual'],
            ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Copy_Number_Alteration'], ['BRAF', 'S1', '2']),
    'gistic': ('CnaAnnotator.py', [], ['Hugo_Symbol', 'S1'], ['BRAF', '2']),
    'fusion': ('FusionAnnotator.py', [], ['Tumor_Sample_Barcode', 'Fusion'], ['S1', 'BRAF-RAF1']),
    'sv': ('StructuralVariantAnnotator.py', [],
           ['Tumor_Sample_Barcode', 'GeneA', 'GeneB', 'Sv_Type'], ['S1', 'BRAF', 'RAF1', 'FUSION']),
}


@pytest.fixture
def api(monkeypatch):
    state = {'calls': [], 'info': {'oncoTreeVersion': 'oncotree_test'}, 'types': TUMOR_TYPES,
             'tree_status': 200, 'info_status': 200}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def respond(self, status, body):
            self.send_response(status)
            self.send_header('Content-Type', 'application/json')
            self.end_headers()
            self.wfile.write(json.dumps(body).encode())

        def do_GET(self):
            url = urlsplit(self.path)
            state['calls'].append(('GET', url.path, parse_qs(url.query), self.headers.get('Authorization')))
            if url.path == '/api/v1/info':
                self.respond(state['info_status'], state['info'])
            elif url.path == '/oncotree':
                self.respond(state['tree_status'], state['types'])
            else:
                self.respond(404, {})

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
            state['calls'].append(('POST', self.path, body, self.headers.get('Authorization')))
            self.respond(200, [{'geneExist': True, 'variantExist': True, 'oncogenic': 'Unknown'} for _ in body])

    server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    thread = threading.Thread(target=server.serve_forever, kwargs={'poll_interval': 0.01}, daemon=True)
    thread.start()
    state['url'] = 'http://127.0.0.1:%s' % server.server_port
    monkeypatch.setattr(core, 'ONCOTREE_API_URL', state['url'] + '/oncotree', raising=False)
    for name in ['oncokb_api_url', 'oncokb_annotation_api_url', 'oncokb_api_bearer_token', 'sampleidsfilter']:
        monkeypatch.setattr(core, name, getattr(core, name))
    core.sampleidsfilter = None
    try:
        yield state
    finally:
        server.shutdown()
        thread.join()
        server.server_close()


def run_cli(kind, tmp_path, monkeypatch, api, default='', clinical=None, row_type=None, extra_rows=None,
            sample_filter=None, row_header='ONCOTREE_CODE'):
    script, options, headers, row = FORMATS[kind]
    headers, row = list(headers), list(row)
    if row_type is not None:
        headers.append(row_header)
        row.append(row_type)
    input_file, output_file = tmp_path / 'input.tsv', tmp_path / 'output.tsv'
    with input_file.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerows([headers, row] + (extra_rows or []))
    argv = [script, '-i', str(input_file), '-o', str(output_file), '-u', api['url'], '-b', 'test-token'] + options
    if default:
        argv.extend(['-t', default])
    if clinical is not None:
        clinical_file = tmp_path / 'clinical.tsv'
        clinical_types = clinical if isinstance(clinical, dict) else {'S1': clinical}
        with clinical_file.open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['SAMPLE_ID', 'ONCOTREE_CODE'])
            writer.writerows(clinical_types.items())
        argv.extend(['-c', str(clinical_file)])
    if sample_filter is not None:
        filter_file = tmp_path / 'samples.txt'
        filter_file.write_text('\n'.join(sample_filter))
        argv.extend(['-s', str(filter_file)])
    monkeypatch.setattr(sys, 'argv', argv)
    runpy.run_path(str(Path(__file__).parent / script), run_name='__main__')
    return output_file


@pytest.mark.parametrize('source,kind', [
    (source, kind) for source in ['default', 'clinical', 'row'] for kind in FORMATS
    if not (kind == 'gistic' and source == 'row')
])
def test_cli_rejects_unknown_type_before_annotation_or_output(kind, source, tmp_path, monkeypatch, api, caplog):
    kwargs = {source if source != 'row' else 'row_type': 'BLAH'}
    with pytest.raises(SystemExit) as error:
        run_cli(kind, tmp_path, monkeypatch, api, **kwargs)
    assert error.value.code == 2
    assert 'BLAH' in caplog.text
    assert not (tmp_path / 'output.tsv').exists()
    assert not any(call[0] == 'POST' for call in api['calls'])


@pytest.mark.parametrize('kind', FORMATS)
def test_cli_accepts_valid_types_and_preserves_clinical_precedence(kind, tmp_path, monkeypatch, api):
    kwargs = {'default': 'lung adenocarcinoma', 'clinical': ' MDS/MPN '}
    if kind != 'gistic':
        kwargs['row_type'] = 'BRCA'
    output = run_cli(kind, tmp_path, monkeypatch, api, **kwargs)
    with output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len(rows) == 1
    assert rows[0]['ANNOTATED'] == 'True'
    posts = [call for call in api['calls'] if call[0] == 'POST']
    assert posts and all(query['tumorType'] == 'MDS/MPN' for call in posts for query in call[2])
    tree_calls = [call for call in api['calls'] if call[1] == '/oncotree']
    assert len(tree_calls) == 1
    assert tree_calls[0][2] == {'version': ['oncotree_test'], 'flat': ['true']}
    assert tree_calls[0][3] is None  # Never send the OncoKB bearer token to OncoTree.
    assert all(call[3] == 'Bearer test-token' for call in api['calls'] if call[1].startswith('/api/'))


@pytest.mark.parametrize('tumor_type', [
    'LUAD', 'luad', 'Lung Adenocarcinoma', 'Non-Small Cell Lung Cancer', 'MDS/MPN',
    'ICPN', 'IPN', 'MBLNWS', 'PANEC', 'All Solid Tumors', 'ALL_SOLID_TUMORS',
])
def test_cli_accepts_codes_names_main_types_and_special_types(tumor_type, tmp_path, monkeypatch, api):
    output = run_cli('maf', tmp_path, monkeypatch, api, default=tumor_type)
    assert output.exists()


def test_late_invalid_row_preserves_existing_output(tmp_path, monkeypatch, api):
    output = tmp_path / 'output.tsv'
    output.write_text('previous complete result\n')
    extra_rows = [['BRAF', 'S1', 'p.V600E', 'LUAD']] * 205 + [['BRAF', 'S1', 'p.V600E', 'BLAH']]
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, row_type='LUAD', extra_rows=extra_rows)
    assert error.value.code == 2
    assert output.read_text() == 'previous complete result\n'
    assert not any(call[0] == 'POST' for call in api['calls'])


@pytest.mark.parametrize('info', [{}, {'oncoTreeVersion': None}, {'oncoTreeVersion': 2025}, []])
def test_missing_version_stops_before_output(info, tmp_path, monkeypatch, api, caplog):
    api['info'] = info
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, default='LUAD')
    assert error.value.code == 2
    assert 'oncoTreeVersion' in caplog.text
    assert not (tmp_path / 'output.tsv').exists()


@pytest.mark.parametrize('payload', [None, [], {}, [{'unexpected': 'LUAD'}], ['LUAD']])
def test_malformed_metadata_stops_before_output(payload, tmp_path, monkeypatch, api, caplog):
    api['types'] = payload
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, default='LUAD')
    assert error.value.code == 2
    assert 'OncoTree' in caplog.text
    assert not (tmp_path / 'output.tsv').exists()


@pytest.mark.parametrize('service', ['info', 'tree'])
def test_metadata_http_error_stops_before_output(service, tmp_path, monkeypatch, api, caplog):
    api[service + '_status'] = 403
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, default='LUAD')
    assert error.value.code == 2
    assert 'validate' in caplog.text
    assert 'test-token' not in caplog.text
    assert not (tmp_path / 'output.tsv').exists()


@pytest.mark.parametrize('tumor_type', ['', '   '])
def test_missing_optional_tumor_type_needs_no_metadata(tumor_type, tmp_path, monkeypatch, api):
    output = run_cli('maf', tmp_path, monkeypatch, api, default=tumor_type)
    assert output.exists()
    assert not any(call[0] == 'GET' for call in api['calls'])


@pytest.mark.parametrize('kind', [kind for kind in FORMATS if kind != 'gistic'])
def test_clinical_type_overrides_unrecognized_row_type(kind, tmp_path, monkeypatch, api):
    output = run_cli(kind, tmp_path, monkeypatch, api, clinical='LUAD', row_type='BLAH')
    assert output.exists()
    assert all(query['tumorType'] == 'LUAD' for call in api['calls'] if call[0] == 'POST' for query in call[2])


def test_sample_filter_excludes_invalid_row_type(tmp_path, monkeypatch, api):
    output = run_cli('maf', tmp_path, monkeypatch, api, row_type='LUAD', sample_filter=['S1'],
                     extra_rows=[['BRAF', 'S2', 'p.V600E', 'BLAH']])
    with output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len(rows) == 1
    assert rows[0]['Tumor_Sample_Barcode'] == 'S1'


def test_sample_filter_excludes_invalid_clinical_type(tmp_path, monkeypatch, api):
    output = run_cli('maf', tmp_path, monkeypatch, api, clinical={'S1': 'LUAD', 'S2': 'BLAH'}, sample_filter=['S1'])
    assert output.exists()


@pytest.mark.parametrize('kind', [kind for kind in FORMATS if kind != 'gistic'])
@pytest.mark.parametrize('header', ['ONCOTREE_CODE', 'CANCER_TYPE'])
def test_row_type_overrides_default(kind, header, tmp_path, monkeypatch, api):
    output = run_cli(kind, tmp_path, monkeypatch, api, default='LUAD', row_type=' PANEC ', row_header=header)
    assert output.exists()
    assert all(query['tumorType'] == 'PANEC' for call in api['calls'] if call[0] == 'POST' for query in call[2])


def test_ontology_root_is_not_a_tumor_type(tmp_path, monkeypatch, api):
    api['types'] = TUMOR_TYPES + [{'code': 'TISSUE', 'name': 'Tissue', 'mainType': 'Tissue', 'level': 0}]
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, default='TISSUE')
    assert error.value.code == 2


@pytest.mark.parametrize('service', ['info', 'tree'])
def test_metadata_timeout_is_reported_without_output(service, tmp_path, monkeypatch, api, caplog):
    original_session = core.requests_retry_session

    def retry_session(*args, **kwargs):
        session = original_session(*args, **kwargs)
        original_get = session.get

        def get(url, *get_args, **get_kwargs):
            if (service == 'info' and url.endswith('/info')) or (service == 'tree' and url == core.ONCOTREE_API_URL):
                raise requests.Timeout('metadata request timed out')
            return original_get(url, *get_args, **get_kwargs)

        monkeypatch.setattr(session, 'get', get)
        return session

    monkeypatch.setattr(core, 'requests_retry_session', retry_session)
    with pytest.raises(SystemExit) as error:
        run_cli('maf', tmp_path, monkeypatch, api, default='LUAD')
    assert error.value.code == 2
    assert 'Cannot validate tumor types' in caplog.text
    assert not (tmp_path / 'output.tsv').exists()
