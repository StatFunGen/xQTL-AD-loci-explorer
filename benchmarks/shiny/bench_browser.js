// Browser benchmark for the AD Loci Explorer plots.
// usage: node bench_browser.js <url> <reps> <out.json>
const { chromium } = require('playwright');
const [url, repsArg, out] = process.argv.slice(2);
const reps = parseInt(repsArg || '20', 10);
const INIT = `
  window.__t = {}; window.__v = {}; window.__first = {};
  const T0 = performance.timeOrigin;
  const now = () => performance.now();
  document.addEventListener('DOMContentLoaded', () => {
    jQuery(document).on('shiny:connected', () => __t.connected = now());
    jQuery(document).on('shiny:sessioninitialized', () => __t.init = now());
    jQuery(document).on('shiny:value', e => { const id = e.target.id || e.name;
      __v[id] = now(); if (!__first[id]) __first[id] = now(); });
    jQuery(document).on('shiny:idle', () => __t.idle = now());
  });`;
// wait until a plot output has painted content (img decoded or plotly svg drawn)
const painted = (id) => `(() => { const o = document.getElementById('${id}'); if (!o) return false;
  if (o.classList.contains('recalculating')) return false;
  const im = o.querySelector('img'); if (im) return im.complete && im.naturalWidth > 0;
  return !!o.querySelector('.sankey .node-rect, .main-svg'); })()`;
async function waitPaint(page, id, timeout = 60000) {
  await page.waitForFunction(painted(id), null, { timeout, polling: 'raf' });
  return page.evaluate(() => performance.now());
}
(async () => {
  const browser = await chromium.launch();
  const res = [];
  for (let r = 0; r < reps; r++) {
    const ctx = await browser.newContext({ viewport: { width: 1366, height: 900 } });
    const page = await ctx.newPage();
    await page.addInitScript(INIT);
    await page.route(/fonts\.(googleapis|gstatic)\.com/, r => r.abort());
    const row = { rep: r };
    try {
      await page.goto(url, { waitUntil: 'domcontentloaded' });
      row.search_ready = await (async () => { await page.waitForFunction(
        () => window.__t && __t.init && document.getElementById('hero_search') !== null, null, { timeout: 60000 });
        return page.evaluate(() => __t.init); })();
      row.landscape = await waitPaint(page, 'p_landscape');
      row.sankey = await waitPaint(page, 'home_river');
      await page.waitForFunction(() => __t.idle && !document.querySelector('.recalculating'), null, { timeout: 60000 });
      row.home_idle = await page.evaluate(() => performance.now());
      // Trans tab: first draw
      let t0 = await page.evaluate(() => performance.now());
      await page.evaluate(() => { const a = document.querySelector('a[data-value="Trans"]');
        if (window.bootstrap && bootstrap.Tab) bootstrap.Tab.getOrCreateInstance(a).show(); else jQuery(a).tab('show'); });
      await page.waitForFunction(() => __v.trans_circos, null, { timeout: 60000 });
      row.trans_first = (await waitPaint(page, 'trans_circos')) - t0;
      const locs = await page.evaluate(() => { const s = document.getElementById('tn_loc');
        const cur = s.selectize ? s.selectize.getValue() : s.value;
        const all = s.selectize ? Object.keys(s.selectize.options) : [...s.options].map(o => o.value);
        return [cur].concat(all.filter(v => v && v !== cur).slice(0, 1)); });
      row.locs = locs;
      const pick = async (v) => {
        await page.evaluate(() => { delete __v.trans_circos; });
        const s = await page.evaluate(() => performance.now());
        await page.evaluate(v => { const el = document.getElementById('tn_loc');
          if (el.selectize) el.selectize.setValue(v); else Shiny.setInputValue('tn_loc', v); }, v);
        await page.waitForFunction(() => __v.trans_circos, null, { timeout: 60000 });
        return (await waitPaint(page, 'trans_circos')) - s; };
      row.trans_B = await pick(locs[1]);
      row.trans_A_again = await pick(locs[0]);
      row.trans_B_again = await pick(locs[1]);
    } catch (e) { row.error = String(e).slice(0, 200); }
    res.push(row); console.error(JSON.stringify(row));
    await ctx.close();
  }
  await browser.close();
  require('fs').writeFileSync(out, JSON.stringify(res, null, 1));
})();
