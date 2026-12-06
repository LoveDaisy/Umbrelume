"""Lightweight exporter/contract tests; the real browser gate runs separately."""
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from eclipse.aerosol import AerosolColumn, ft_growth_factor
from eclipse.atmosphere import Atmosphere
from eclipse.rays import build_ray_table
from eclipse.transport import Geometry, receiver_quadrature
from tools.export_web_demo import (
    MAX_DATA_BYTES, export_site, pack_arrays, preset_columns, radius_grid, sha256,
)
from validation.check_web_demo import (
    QuietHandler, await_ready, buffer_inventory, compare, evaluate_async, lazy_loading_checks,
    parameter_cases, production, quantities,
)


@pytest.fixture(scope='module')
def exported(tmp_path_factory):
    out = tmp_path_factory.mktemp('web')/'site'
    manifest = export_site(out)
    return out, manifest


def unpack(site, descriptor):
    encoded = (site/descriptor['file']).read_bytes()
    assert sha256(encoded) == descriptor['sha256']
    assert len(encoded) == descriptor['byteLength']
    raw = gzip.decompress(encoded)
    assert len(raw) == descriptor['decodedByteLength']
    fields = {}
    for name, field in descriptor['fields'].items():
        dtype = np.dtype(field['dtype'])
        count = int(np.prod(field['shape']))
        assert count*dtype.itemsize == field['byteLength']
        fields[name] = np.frombuffer(raw, dtype=dtype, offset=field['offset'], count=count).reshape(field['shape'])
    return fields


def test_export_contract_and_exact_sharing(exported):
    site, m = exported
    assert m['schema_version'] == 2
    assert m['data_bytes'] <= MAX_DATA_BYTES
    assert buffer_inventory(m)['pass']
    common = unpack(site, m['common'])
    np.testing.assert_array_equal(common['radius'], radius_grid())
    np.testing.assert_array_equal(common['wave'], np.arange(380, 781, 5))
    assert common['reference'].shape == (81,)
    assert m['defaults']['preset'] == 'opac'
    assert set(m['presets']) == set(preset_columns())
    assert len(m['families']) == 4
    assert len({p['family'] for n, p in m['presets'].items() if n.startswith('calibrated:')}) == 1
    for rh, value in m['rh_knots']:
        assert value == ft_growth_factor(rh)
    for name, p in m['presets'].items():
        descriptor = m['families'][p['family']]
        family = unpack(site, descriptor)
        grid = {k: common[v] for k, v in m['geometries'][descriptor['geometry']].items()}
        assert set(family) == {'components', 'factors'}
        assert family['components'].shape[1] == len(p['amplitudes'])-2 == len(p['layers'])
        assert family['components'].shape[0] == len(grid['b'])
        assert grid['components'].shape == (len(grid['b']), 2)
        assert grid['index'].dtype == np.dtype('<u2')
        ids = np.cumsum(grid['weightDelta'], dtype=np.int64)
        assert ids.min() >= 0 and ids.max() < len(common['weight'])
        assert grid['index'].shape == ids.shape
        assert grid['offsets'][-1] == len(grid['index'])
        assert np.all(common['weight'] >= 0)
        assert common['weight'].dtype == np.dtype('<f4')
        assert common['outer'][-1] == 1
        assert grid['offsets'][-1] == grid['offsets'][-2]  # Vacuum: no supported atmospheric ring.
        if name.startswith('calibrated:'):
            assert p['kind'] == 'calibrated'
            assert p['provenance']['calibrated_not_physical_prior']
            assert p['provenance']['sha256']


@pytest.fixture(scope='module')
def compact_arrays(exported):
    site, m = exported
    return unpack(site, m['common']), {k: unpack(site, d) for k, d in m['families'].items()}


@pytest.mark.parametrize(('preset', 'du', 'aod', 'rh'), [
    ('none', 0, .013, .5), ('none', 600, .013, .5),
    ('opac', 300, .013, .5), ('opac', 600, .2, .99), ('opac', 175, 0, .85),
    ('opac-ft', 175, .03, .85), ('opac-ft', 0, .001, .5),
    ('calibrated:june2011', 600, .013, .5),
])
def test_compact_precision_against_production(exported, compact_arrays, preset, du, aod, rh):
    """Quantized bytes vs fresh production integration, with unchanged tolerances."""
    from eclipse.color import finish_display
    _, m = exported
    c, families = compact_arrays
    selected = m['presets']['none' if preset in ('opac', 'opac-ft') and aod == 0 else preset]
    descriptor = m['families'][selected['family']]
    a = families[selected['family']]
    grid = {k: c[v] for k, v in m['geometries'][descriptor['geometry']].items()}
    amplitudes = np.array(selected['amplitudes'][2:])
    if preset in ('opac', 'opac-ft') and aod > 0:
        amplitudes[0] = aod*ft_growth_factor(rh)
    tau = grid['components'] @ (c['factors']*np.array([1., du])[:, None])
    tau += (a['components']*amplitudes) @ a['factors']
    nodes = np.exp(-tau)
    weights = c['weight'][np.cumsum(grid['weightDelta'], dtype=np.int64)]
    # Include inner umbra, boundary cells, and vacuum without duplicating the
    # full 87-case real-browser gate in the lightweight pytest suite.
    radii = np.array([0, 1_000_000, 2_860_000, 4_640_000, 6_000_000, 9_000_000])
    indices = np.searchsorted(c['radius'], radii)
    t = []
    for i in indices:
        lo, hi = grid['offsets'][i:i+2]
        t.append(weights[lo:hi].astype(float) @ nodes[grid['index'][lo:hi]] + c['outer'][i])
    t = np.array(t)
    xyz = (t*c['reference']) @ c['cie']
    rgb = xyz @ c['rgbMatrix'].T
    xyz /= c['referenceXYZ'][1]
    actual = dict(transmission=t, xyz=xyz, rgb=rgb, relativeY=xyz[:, 1],
                  displays={str(ev): finish_display(rgb, ev) for ev in (-4, 0, 8, 12, 20)})
    reference = production(dict(preset=preset, du=du, aod=aod, rh=rh), radii)
    checks = quantities(actual, reference)
    assert all(q['pass'] for q in checks.values()), checks


def test_export_byte_determinism_and_only_out(exported, tmp_path):
    site, _ = exported
    second = tmp_path/'second'
    export_site(second)
    files = sorted(p.relative_to(site) for p in site.rglob('*') if p.is_file())
    assert files == sorted(p.relative_to(second) for p in second.rglob('*') if p.is_file())
    for relative in files:
        assert (site/relative).read_bytes() == (second/relative).read_bytes(), relative
    assert sorted(p.name for p in tmp_path.iterdir()) == ['second']


def test_export_rejects_existing_output_before_writing(tmp_path):
    out = tmp_path/'not-empty'
    out.mkdir()
    marker = out/'keep.txt'
    marker.write_text('do not overwrite')
    with pytest.raises(ValueError, match='empty'):
        export_site(out)
    assert marker.read_text() == 'do not overwrite'
    link = tmp_path/'link'
    link.symlink_to(out, target_is_directory=True)
    with pytest.raises(ValueError, match='symlink'):
        export_site(link)
    marker2 = tmp_path/'file'
    marker2.write_text('preserve')
    with pytest.raises(ValueError):
        export_site(marker2)
    assert marker2.read_text() == 'preserve'


def test_array_endian_offsets_and_finite_shape():
    raw, fields = pack_arrays({'ids': np.array([1, 2, 3]), 'weights': np.array([[.125, .5]])})
    assert fields['ids']['dtype'] == '<u4'
    assert fields['weights']['offset'] == 16
    assert raw[12:16] == b'\0'*4
    np.testing.assert_array_equal(np.frombuffer(raw, dtype='<f8', offset=16), [.125, .5])


def test_compact_array_types_and_alignment():
    values = {'index': np.array([1, 65535], dtype='<u2'),
              'weightDelta': np.array([0, 10, -3], dtype='<i4'),
              'weight': np.array([.125, .5], dtype='<f4')}
    raw, fields = pack_arrays(values)
    for name, a in values.items():
        f = fields[name]
        assert f['dtype'] == a.dtype.str
        assert f['offset'] % 8 == 0
        np.testing.assert_array_equal(np.frombuffer(raw, dtype=f['dtype'], offset=f['offset'], count=a.size), a)


def test_geometry_invariance_is_scoped_to_active_grid_family():
    base = build_ray_table(Atmosphere(), aerosol_profile=AerosolColumn.opac_default())
    changed = build_ray_table(Atmosphere(ozone_du=600), aerosol_profile=AerosolColumn.opac_default(.2, .99))
    for field in ('altitude_m', 'impact_m', 'bending_rad'):
        np.testing.assert_array_equal(getattr(base, field), getattr(changed, field))
    for r in (0, 2e6, 4.65e6, 8e6, 9e6):
        old = receiver_quadrature(base, r, Geometry())
        new = receiver_quadrature(changed, r, Geometry())
        for a, b in zip(old, new, strict=True):
            np.testing.assert_array_equal(a, b)
    none = build_ray_table(Atmosphere())
    assert len(none.altitude_m) != len(base.altitude_m)
    _, a, b = np.intersect1d(base.altitude_m, none.altitude_m, return_indices=True)
    np.testing.assert_array_equal(base.impact_m[a], none.impact_m[b])
    np.testing.assert_array_equal(base.bending_rad[a], none.bending_rad[b])


def test_cross_gate_never_accepts_zero_or_wrong_samples():
    with pytest.raises(ValueError, match='empty'):
        compare([], np.array([]), 2e-12, 2e-8)
    with pytest.raises(ValueError, match='mismatched'):
        compare([1], np.array([1, 2]), 2e-12, 2e-8)
    with pytest.raises(ValueError, match='nonfinite'):
        compare([np.nan], np.array([1]), 2e-12, 2e-8)
    assert not compare([1.01], np.array([1.]), 2e-12, 2e-8)['pass']
    cases = parameter_cases(preset_columns())
    assert len(cases) == 87
    assert {row['preset'] for row in cases} == set(preset_columns())
    assert json.loads(json.dumps(cases)) == cases


def test_workflow_failure_blocks_deploy_and_all_core_changes_are_covered():
    import yaml
    root = Path(__file__).resolve().parents[1]
    workflow = yaml.load((root/'.github/workflows/web-demo.yml').read_text(), Loader=yaml.BaseLoader)
    triggers = workflow['on']
    assert 'pull_request' in triggers and triggers['push']['branches'] == ['main']
    assert 'paths' not in triggers['pull_request'] if isinstance(triggers['pull_request'], dict) else True
    assert 'paths' not in triggers['push']
    validate, deploy = workflow['jobs']['validate'], workflow['jobs']['deploy']
    assert deploy['needs'] == 'validate'
    assert 'always()' not in deploy['if']
    assert "github.ref == 'refs/heads/main'" in deploy['if']
    assert deploy['permissions'] == {'contents': 'read', 'pages': 'write', 'id-token': 'write'}
    assert workflow['permissions'] == {'contents': 'read'}
    assert deploy['environment']['name'] == 'github-pages'
    assert deploy['concurrency']['cancel-in-progress'] == 'false'
    gate = [step for step in validate['steps'] if 'validation.check_web_demo' in step.get('run', '')]
    assert len(gate) == 1 and 'continue-on-error' not in gate[0]
    # With needs' default success guard, a failed gate cannot make a deploy job
    # eligible. No always()/continue-on-error path bypasses this dependency.
    assert all(step.get('continue-on-error', 'false') == 'false' for step in validate['steps'])
    commands = '\n'.join(step.get('run', '') for step in deploy['steps'])
    assert 'export_web_demo.py' not in commands
    assert 'source_sha' in commands and 'manifest_sha256' in commands and "report['pass']" in commands
    for job in (validate, deploy):
        for step in job['steps']:
            if 'uses' in step:
                action, revision = step['uses'].split('@')
                assert len(revision) == 40 and all(c in '0123456789abcdef' for c in revision), action


@pytest.fixture(scope='module')
def web_browser(exported):
    """Optional real-app tests; enable with uv sync --group web + playwright install chromium."""
    from functools import partial
    from http.server import ThreadingHTTPServer
    import threading

    playwright = pytest.importorskip('playwright.sync_api')
    site, _ = exported
    with playwright.sync_playwright() as p:
        if not Path(p.chromium.executable_path).exists():
            pytest.skip('Playwright Chromium not installed')
        browser = p.chromium.launch()
        server = ThreadingHTTPServer(('127.0.0.1', 0), partial(QuietHandler, directory=str(site.parent)))
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            yield browser, f'http://127.0.0.1:{server.server_port}/{site.name}/'
        finally:
            browser.close()
            server.shutdown()
            server.server_close()
            thread.join()


@pytest.fixture(scope='module')
def web_page(web_browser):
    # Every use navigates before assertions; navigation resets all app state.
    # Reuse the browser context to avoid paying its startup cost per URL case.
    browser, url = web_browser
    page = browser.new_page(viewport={'width': 1280, 'height': 900})
    errors = []
    page.on('pageerror', lambda error: errors.append(str(error)))
    page.add_init_script('''
        window.urlReplacements=[];
        const replace=history.replaceState.bind(history);
        history.replaceState=(...args)=>{urlReplacements.push(String(args[2]));return replace(...args);};
    ''')
    try:
        yield page, url
        assert errors == []
    finally:
        page.context.close()


WEB_DEFAULTS = dict(preset='opac', du=300, aod=.013, rh=.5, ev=9.5, x_m=2860000, y_m=0)


def open_experiment(web_page, query):
    page, url = web_page
    page.goto(url+query)
    await_ready(page)
    assert page.locator('#status').inner_text() == ''
    assert page.locator('#controls').is_enabled()
    return page


@pytest.mark.parametrize(('query', 'changed'), [
    ('', {}),
    ('?preset=opac&du=0&x_km=2860&ev=12', dict(du=0, ev=12)),
    ('?preset=none&du=300&x_km=0&ev=14', dict(preset='none', x_m=0, ev=14)),
    ('?preset=opac-ft&du=175&aod=0.03&rh=85&ev=-4&x_km=-1000&y_km=2000',
     dict(preset='opac-ft', du=175, aod=.03, rh=.85, ev=-4, x_m=-1000000, y_m=2000000)),
    ('?du=600&aod=0.2&rh=0.99&ev=20&x_km=0&y_km=-7000',
     dict(du=600, aod=.2, rh=.99, ev=20, x_m=0, y_m=-7000000)),
    ('?aod=0&rh=50', dict(aod=0)),
    ('?aod=.001&rh=0.5', dict(aod=.001)),
    ('?rh=99', dict(rh=.99)),
    ('?preset=missing&du=601&aod=0.201&rh=100&ev=21&x_km=9000&y_km=-9000', {}),
    ('?preset=__proto__&du=-1&aod=-0.1&rh=0.49&ev=-4.1', {}),
    ('?du=NaN&aod=Infinity&rh=nonsense&ev=NaN&x_km=Infinity&y_km=NaN', {}),
    ('?du=&aod=%20&rh=&ev=&x_km=&y_km=', {}),
    ('?du=0x10&aod=.0001&rh=1&ev=hello&x_km=1km', {}),
    ('?du=175&aod=bad&rh=85&ev=12&x_km=0&y_km=bad', dict(du=175, rh=.85, ev=12, x_m=0)),
    ('?rh=49', {}),
    ('?rh=.995', {}),
    ('?x_km=6000&y_km=6000', {}),  # Each coordinate fits; the whole moon does not.
    ('?preset=none&aod=0.2&rh=99&du=0', dict(preset='none', du=0, aod=.2, rh=.99)),
])
def test_url_startup_parameters(web_page, query, changed):
    page = open_experiment(web_page, query)
    expected = {**WEB_DEFAULTS, **changed}
    assert page.evaluate('demo.state') == expected
    assert page.locator('#preset').input_value() == expected['preset']
    assert float(page.locator('#ev').input_value()) == expected['ev']
    assert float(page.locator('#rh').input_value()) == expected['rh']*100
    assert page.locator('#moon-marker').get_attribute('cx') == str(expected['x_m']//1000)


def test_url_calibrated_preset_ignores_aerosol_overrides(web_page, exported):
    from urllib.parse import urlencode
    _, manifest = exported
    preset = next(key for key in manifest['presets'] if key.startswith('calibrated:'))
    page = open_experiment(web_page, '?'+urlencode(dict(preset=preset, du=0, aod=.2, rh=99)))
    assert page.evaluate('demo.state') == {**WEB_DEFAULTS, 'preset': preset, 'du': 0, 'aod': .2, 'rh': .99}
    assert page.locator('#aod').is_disabled()
    assert page.locator('#rh').is_disabled()
    assert '已拟合' in page.locator('#identity').inner_text()
    transmission = page.evaluate('Array.from(demo.field.transmission)')
    open_experiment(web_page, '?'+urlencode(dict(preset=preset, du=0)))
    assert page.evaluate('Array.from(demo.field.transmission)') == transmission


def test_url_position_at_whole_moon_domain_boundary(web_page, exported):
    _, manifest = exported
    limit = 9000000-manifest['moon_radius_m']
    page = open_experiment(web_page, f'?x_km=0&y_km={limit/1000}')
    assert page.evaluate('demo.state.y_m') == pytest.approx(limit)
    assert page.evaluate('demo.state.x_m') == 0


@pytest.mark.parametrize('source', [None, 'wonderloom', 'other', 'https://evil.example',
                                    '//evil.example', 'Wonderloom', 'wonderloom/'])
def test_url_return_link_allowlist_and_sync(web_page, source):
    from urllib.parse import parse_qs, urlencode, urlsplit
    query = '' if source is None else '?'+urlencode({'from': source})
    page = open_experiment(web_page, query)
    link = page.locator('header a:visible')
    if source == 'wonderloom':
        assert link.count() == 1
        assert link.inner_text() == '← Wonderloom'
        assert link.get_attribute('href') == 'https://wonderloom.space/projects/umbrelume/'
        page.set_viewport_size({'width': 390, 'height': 844})
        assert link.is_visible()
        assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
    else:
        assert link.count() == 0
    page.locator('#ev').fill('12')
    page.wait_for_function('urlReplacements.length===1')
    actual = parse_qs(urlsplit(page.url).query)
    assert actual == ({'from': ['wonderloom'], 'ev': ['12']} if source == 'wonderloom' else {'ev': ['12']})


@pytest.mark.parametrize('source', ['', '?from=wonderloom'])
def test_url_debounced_sync_roundtrip_and_reset(web_page, source):
    from urllib.parse import parse_qs, urlsplit
    page = open_experiment(web_page, source+'#experiment')
    immediate_replacements = page.evaluate('''()=>{
        history.replaceState({marker:42},'',location.href);
        urlReplacements.length=0;
        for(let du=100;du<=120;du++) {
            document.querySelector('#du').value=du;
            document.querySelector('#du').dispatchEvent(new Event('input'));
        }
        for(const [id,value] of [['preset','opac-ft'],['aod','30'],['rh','85'],['ev','12']]) {
            const control=document.getElementById(id);control.value=value;
            control.dispatchEvent(new Event('input'));
        }
        document.querySelector('#moon').dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowRight'}));
        return urlReplacements.length;
    }''')
    # Inspect in the same JS task: a second browser round-trip could exceed the
    # 250 ms debounce on a loaded host even when the implementation is correct.
    assert immediate_replacements == 0  # Not one call per input event.
    page.wait_for_function('urlReplacements.length===1')
    expected = {**WEB_DEFAULTS, 'preset': 'opac-ft', 'du': 120, 'aod': .03, 'rh': .85, 'ev': 12, 'x_m': 2910000}
    assert page.evaluate('demo.state') == expected
    parsed = urlsplit(page.url)
    assert parsed.path == urlsplit(web_page[1]).path and parsed.fragment == 'experiment'
    assert page.evaluate('history.state') == {'marker': 42}
    assert parse_qs(parsed.query) == {
        **({'from': ['wonderloom']} if source else {}), 'preset': ['opac-ft'], 'du': ['120'],
        'aod': ['0.03'], 'rh': ['85'], 'ev': ['12'], 'x_km': ['2910'],
    }
    page.wait_for_timeout(350)
    assert page.evaluate('urlReplacements.length') == 1
    page.reload()
    await_ready(page)
    assert page.evaluate('demo.state') == expected
    page.locator('#reset').click()
    page.wait_for_function('urlReplacements.length===1')
    assert page.evaluate('demo.state') == WEB_DEFAULTS
    assert page.url == web_page[1]+source+'#experiment'


def test_url_fractional_values_match_controls_and_readouts(web_page):
    page = open_experiment(web_page, '?du=175.4&aod=.00149&rh=.504&ev=8.04')
    assert page.evaluate('demo.state') == {**WEB_DEFAULTS, 'du': 175.4, 'aod': .00149, 'rh': .504, 'ev': 8.04}
    for key, value, label in [('du', 175.4, '175.4 DU'), ('aod', 1.49, '0.00149'),
                              ('rh', 50.4, '50.4%'), ('ev', 8.04, '+8.04 EV')]:
        assert float(page.locator('#'+key).input_value()) == value
        assert page.locator('#'+key+'-value').inner_text() == label
    # A subsequent native slider gesture restores the normal UI step, including
    # the minimum positive AOD. It must not generate a fatal sub-step value.
    page.locator('#aod').fill('0.4')
    page.wait_for_function('demo.state.aod===0 && demo.queue.active===null')
    assert page.locator('#aod').get_attribute('step') == '1'
    assert page.locator('#status').inner_text() == ''
    assert page.locator('#controls').is_enabled()


@pytest.mark.parametrize('fixed', ['none', 'calibrated'])
def test_url_fixed_preset_retains_inactive_settings_across_reload(web_page, exported, fixed):
    _, manifest = exported
    if fixed == 'calibrated':
        fixed = next(key for key in manifest['presets'] if key.startswith('calibrated:'))
    page = open_experiment(web_page, '?aod=.03&rh=85')
    page.locator('#preset').select_option(fixed)
    page.wait_for_function('urlReplacements.length===1')
    expected = {**WEB_DEFAULTS, 'preset': fixed, 'aod': .03, 'rh': .85}
    assert page.evaluate('demo.state') == expected
    page.reload()
    await_ready(page)
    assert page.evaluate('demo.state') == expected
    page.locator('#preset').select_option('opac')
    page.wait_for_function('demo.state.preset==="opac" && demo.queue.active===null')
    assert page.evaluate('demo.state') == {**expected, 'preset': 'opac'}
    transmission = page.evaluate('Array.from(demo.field.transmission)')
    open_experiment(web_page, '?aod=.03&rh=85')
    assert page.evaluate('Array.from(demo.field.transmission)') == transmission


def test_lazy_worker_loading_cache_and_failures(web_browser, exported):
    browser, url = web_browser
    checks = lazy_loading_checks(browser, url, exported[1])
    assert all(checks.values()), checks


@pytest.mark.parametrize('query', ['?preset=none', '?preset=opac-ft', '?aod=0'])
def test_initial_url_fetches_only_active_family(web_browser, exported, query):
    browser, url = web_browser
    _, m = exported
    context = browser.new_context()
    requested = []
    context.on('request', lambda request: requested.append(request.url.rsplit('/', 1)[-1])
               if '/data/' in request.url else None)
    try:
        page = context.new_page()
        page.goto(url+query)
        await_ready(page)
        preset = 'opac-ft' if query == '?preset=opac-ft' else 'none'
        descriptor = m['families'][m['presets'][preset]['family']]
        assert sorted(requested) == sorted([Path(m['common']['file']).name, Path(descriptor['file']).name])
    finally:
        context.close()


def test_kernel_lazy_inflight_cache_and_manifest_rejection(web_page):
    page = open_experiment(web_page, '')
    result = evaluate_async(page, '''async()=>{
        const {loadSite,selectFamily,validateManifest}=await import('./kernel.js');
        const fetched=[],original=window.fetch;
        window.fetch=(url,...args)=>{fetched.push(String(url));return original(url,...args);};
        try {
            const data=await loadSite(new URL('./',location.href));
            const initial=Object.keys(data.families);
            const key=data.manifest.presets['opac-ft'].family;
            const [a,b]=await Promise.all([selectFamily(data,key),selectFamily(data,key)]);
            const cached=await selectFamily(data,key);
            const rejected=[];
            for(const mutate of [
                m=>{m.schema_version=1;},
                m=>{m.common.fields.weight.dtype='<f8';},
                m=>{m.common.fields.weightDelta={shape:[1],dtype:'<i4',offset:0,byteLength:4};},
                m=>{m.families[key].geometry='missing';},
                m=>{m.families[key].fields.components.shape[0]++;},
            ]) {
                const manifest=structuredClone(data.manifest);mutate(manifest);
                try{validateManifest(manifest);rejected.push(false);}catch{rejected.push(true);}
            }
            return {initial,defaultKey:data.manifest.presets.opac.family,
                fetched:fetched.filter(u=>u.includes('/data/')).length,
                shared:a===b&&b===cached,rejected};
        } finally {window.fetch=original;}
    }''')
    assert result['initial'] == [result['defaultKey']]
    assert result['fetched'] == 3  # common, OPAC, FT; concurrent/cached FT is one fetch.
    assert result['shared'] and all(result['rejected'])


def test_default_startup_does_not_rewrite_url(web_page):
    page = open_experiment(web_page, '')
    assert page.evaluate('''Object.values(demo.common).every(a=>a.byteLength===a.buffer.byteLength)''')
    page.wait_for_timeout(350)
    assert page.url == web_page[1]
    assert page.evaluate('urlReplacements.length') == 0
