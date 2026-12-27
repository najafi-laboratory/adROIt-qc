"""The reviewer page itself: opens without script errors, and its uploads and exports work.

Skipped unless Playwright and its Chromium are installed:
    pip install playwright && python -m playwright install chromium
"""
from __future__ import annotations

import csv
import io

import pytest

from conftest import N_ROIS, build

playwright = pytest.importorskip("playwright.sync_api")


@pytest.fixture
def page_of(dense_session, tmp_path):
    html, _ = build(dense_session, tmp_path / "out")
    with playwright.sync_playwright() as pw:
        try:
            browser = pw.chromium.launch()
        except Exception as exc:  # browser binary not installed
            pytest.skip(f"Chromium unavailable: {exc}")
        page = browser.new_context(accept_downloads=True, viewport={"width": 1500, "height": 1000}).new_page()
        errors: list[str] = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto(html.as_uri()); page.wait_for_timeout(1500)
        yield page, errors, tmp_path
        browser.close()


def test_page_opens_without_errors(page_of):
    page, errors, _ = page_of
    assert page.evaluate("data.nRois") == N_ROIS
    assert not errors


def test_every_info_icon_opens_bulleted_help(page_of):
    page, errors, _ = page_of
    targets = page.evaluate("[...document.querySelectorAll('.info-button[data-info-target]')].filter(b => b.offsetParent && !b.closest('dialog')).map(b => b.dataset.infoTarget)")
    assert targets
    for t in targets:
        page.click(f".info-button[data-info-target={t}]:visible")
        assert page.evaluate(f"!document.getElementById('{t}').hidden && document.getElementById('{t}').querySelectorAll('li').length > 0"), t
        page.click(f".info-button[data-info-target={t}]:visible")
    assert page.evaluate("[...document.querySelectorAll('details.menu-card')].every(d => d.open)")
    assert page.evaluate("[...document.querySelectorAll('button')].every(b => !/Read more/.test(b.textContent))")
    assert not errors


def test_categorical_upload_filter_and_export(page_of):
    page, errors, tmp = page_of
    f = tmp / "labels.csv"
    f.write_text("roi_index,cell_identity_code,cell_identity_label,zone_code,depth\n" + "".join(f"{k},{1 + k % 2},{'PV' if k % 2 == 0 else 'SST'},{k % 3},{k * 10}\n" for k in range(N_ROIS)))
    page.click("#openCustomRoiUploadDialog"); page.set_input_files("#customRoiUploadFile", str(f)); page.click("#applyCustomRoiUpload"); page.wait_for_timeout(500)
    status = page.evaluate("document.getElementById('customRoiUploadStatus').textContent")
    assert "categorical" in status and "cell identity" in status and "name each code" in status
    assert page.evaluate("cellTypeLabelName(data.cellTypeLabels[1])") == "SST"
    page.evaluate("closeDialog(document.getElementById('customRoiUploadDialog'))")
    page.click("#openMorphologyDialog"); page.wait_for_timeout(300)
    page.check(".custom-category-filter[data-key=zone][value='0']")
    passing = page.evaluate("Array.from({length: data.nRois}, (_, r) => r).filter(r => passesFilter(r, data.morphology[r], readFilter())).length")
    assert passing == len([k for k in range(N_ROIS) if k % 3 == 0])
    cols = page.evaluate("spreadsheetColumns().map(c => c.key)")
    assert {"custom_zone", "custom_zone_label", "custom_depth", "cell_identity_label"} <= set(cols)
    assert not errors


def test_spreadsheet_csv_follows_column_choice(page_of):
    page, errors, _ = page_of
    page.evaluate("setSpreadsheetExcluded(spreadsheetColumns().map(c => c.key).filter(k => !['manual_QC_label', 'roi_area_px'].includes(k)))")
    text = page.evaluate("metricSpreadsheetCsv()")
    rows = list(csv.reader(io.StringIO(text)))
    assert rows[0] == ["roi_index", "manual_QC_label", "roi_area_px"]
    assert len(rows) == N_ROIS + 1 and rows[1][1] == "not labeled"
    page.evaluate("setSpreadsheetExcluded([])")
    assert not errors


def test_selected_roi_heading_follows_label_display(page_of):
    """The trace heading's "of N" must match the visible ROIs after each Show ROIs change, even when the selected ROI stays in view."""
    page, errors, _ = page_of
    page.evaluate("for (let r = 0; r < data.nRois; r++) labels[r] = r % 3 === 0 ? 1 : (r % 3 === 1 ? 0 : 2); setSelected(2); updateLabelControls()")
    page.click("#showRoiSummary")
    for value in ("good", "bad", "unlabeled"):
        page.uncheck(f".roi-display-checkbox[value={value}]")
        shown = page.evaluate("visibleRois.length")
        heading = page.evaluate("document.getElementById('traceTitle').textContent")
        position = page.evaluate("document.getElementById('selectedSortPosition').textContent")
        assert f"of {shown} " in heading, (value, shown, heading)
        assert f"of {shown} " in position, (value, shown, position)
    assert page.evaluate("visibleRois.length") == len([r for r in range(N_ROIS) if r % 3 == 2])
    assert not errors


def test_interval_firing_rate_toggle_filter_sort_and_recompute(page_of):
    page, errors, _ = page_of
    generated = page.evaluate("data.dffMetrics.map(m => m.interval_firing_rate)")
    # the page's own computation agrees with the generator's, in the panel and after Recompute
    page.wait_for_function("Array.isArray(gbuRoiStats)")
    assert page.evaluate("gbuRoiStats.map(s => s.intervalRate)") == pytest.approx(generated)
    # leave ROI 2 with a single event, so it has no interval
    page.evaluate("(() => { const s = spikeTrace(2); s.fill(0); s[300] = 1; recomputeSpikeMetrics(); startGbuSummary(); })()")
    page.wait_for_function("!spikeMetricRunning && Array.isArray(gbuRoiStats)")
    rates = page.evaluate("data.dffMetrics.map(m => m.interval_firing_rate)")
    assert rates[2] is None
    assert [r for k, r in enumerate(rates) if k != 2] == pytest.approx([r for k, r in enumerate(generated) if k != 2])
    # panel switch
    page.evaluate("(() => { labels.fill(1); draw(); })()")
    assert page.evaluate("gbuRateMode") == "count"
    before = page.evaluate("document.getElementById('gbuRateCanvas').toDataURL()")
    page.click("[data-rate-mode=interval]"); page.wait_for_timeout(200)
    assert page.get_attribute("[data-rate-mode=interval]", "aria-pressed") == "true"
    assert page.evaluate("document.getElementById('gbuRateCanvas').toDataURL()") != before
    assert "1 labeled ROI has fewer than 2 events" in page.inner_text("#gbuSummaryNote")
    # sort: the ROI without a value is last in both directions
    for direction in ("asc", "desc"):
        page.evaluate(f"(() => {{ applySortSettings({{metrics: ['interval_firing_rate'], direction: '{direction}'}}); applySort(); }})()")
        order = page.evaluate("Array.from(visibleRois)")
        assert order[-1] == 2
        assert [rates[k] for k in order[:-1]] == sorted((r for r in rates if r is not None), reverse=direction == "desc")
    # filter: a bound excludes ROIs outside it and the ROI without a value, which says why
    cut = sorted(r for r in rates if r is not None)[2]
    page.evaluate(f"writeFilter({{intervalRateMin: {cut}}})")
    assert page.evaluate("Array.from(filterPass)") == [int(r is not None and r >= cut) for r in rates]
    assert page.evaluate("readFilter().intervalRateMin") == pytest.approx(cut)
    rows = list(csv.DictReader(io.StringIO(page.evaluate("metricSpreadsheetCsv()"))))
    assert "not available" in rows[2]["reason"] and rows[2]["firing_rate_median_interval_hz"] == "nan"
    k = 0
    assert float(rows[k]["firing_rate_median_interval_hz"]) == pytest.approx(rates[k], abs=1e-3)
    assert float(rows[k]["median_inter_event_interval_seconds"]) == pytest.approx(1 / rates[k], abs=1e-3)
    assert not errors
