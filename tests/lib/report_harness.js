#!/usr/bin/env node
/*
 * Run filtering_report.html's own script outside a browser, apply a set of choices to
 * its state, and print the selection its export button would download.
 *
 * The page does the filtering itself, so the selection apply_metacell_filter.py reads
 * is computed in JavaScript; tests/checks/metacell_filtering.sh feeds this output to
 * the apply step and checks the result against the fixture. The DOM is stubbed just
 * far enough for the page to initialise; Plotly is a no-op.
 *
 * Usage: report_harness.js REPORT.html CHOICES.json [SUMMARY_OUT.json]
 *
 * SUMMARY_OUT, when given, receives the HTML of the summary panel (statistics,
 * settings and running totals) as the page rendered it for the first sample.
 *
 * CHOICES: { "samples": { "<id>": { maxMito, maxDoublet, maxAlpha, blacklist: [],
 *            cells: { ... }, genes: { ... } } },
 *            "genes": { minUmis, pfam: [], pfamKeep: [], manual } }
 *
 * A sample's "cells" are its per-cell rules (minUmis, excludeDoublets, ...). The top-level
 * "genes" go to every sample named, under its own "genes". Every sample named counts as
 * set at every level; the others stay pending.
 *
 * SUMMARY_OUT also receives "colourings": per sample, the cell scatter's trace names under each
 * colouring it offers, and the published-list card's bars.
 *
 * SUMMARY_OUT also receives "flow": what the selection holds with a level pending, and what
 * "Apply settings to all samples" copies.
 */
"use strict";

const fs = require("fs");
const vm = require("vm");

const [htmlPath, choicesPath, summaryPath] = process.argv.slice(2);
if (!htmlPath || !choicesPath) {
  console.error("Usage: report_harness.js REPORT.html CHOICES.json");
  process.exit(2);
}

const html = fs.readFileSync(htmlPath, "utf8");
const choices = JSON.parse(fs.readFileSync(choicesPath, "utf8"));

const dataMatch = html.match(/<script id="report-data" type="application\/json">([\s\S]*?)<\/script>/);
if (!dataMatch) throw new Error("no report-data block");
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map((m) => m[1]);
if (scripts.length !== 1) throw new Error(`expected one inline script, found ${scripts.length}`);

function element(id) {
  return {
    id,
    value: "",
    checked: false,
    disabled: false,
    textContent: "",
    innerHTML: "",
    dataset: {},
    style: {},
    files: null,
    max: "100",
    min: "0",
    // The classes, kept, so the checks can tell which of two views shows
    classList: {
      _set: new Set(),
      toggle(name, force) {
        const on = force === undefined ? !this._set.has(name) : !!force;
        if (on) this._set.add(name);
        else this._set.delete(name);
        return on;
      },
      add(...names) {
        names.forEach((n) => this._set.add(n));
      },
      remove(...names) {
        names.forEach((n) => this._set.delete(n));
      },
      contains(name) {
        return this._set.has(name);
      },
    },
    addEventListener() {},
    querySelector() {
      return element();
    },
    querySelectorAll() {
      return [];
    },
    insertAdjacentHTML() {},
    appendChild() {},
    remove() {},
    click() {},
    scrollIntoView() {},
    closest() {
      return null;
    },
    setAttribute() {},
    getAttribute() {
      return null;
    },
    // Plotly's event API, recorded so drags and clicks on the plots can be replayed
    _handlers: {},
    on(event, fn) {
      this._handlers[event] = fn;
    },
  };
}

const elements = new Map();
const document = {
  activeElement: null,
  addEventListener() {},
  body: element("body"),
  getElementById(id) {
    if (id === "report-data") return { textContent: dataMatch[1] };
    if (!elements.has(id)) elements.set(id, element(id));
    return elements.get(id);
  },
  querySelector() {
    return element();
  },
  querySelectorAll() {
    return [];
  },
  createElement() {
    return element();
  },
};

const context = vm.createContext({
  document,
  window: {},
  console,
  // The traces each plot was last drawn with, so the colourings can be read back
  Plotly: {
    react(el, data) {
      if (el) el._data = data;
    },
    purge() {},
  },
  requestAnimationFrame: () => 0, // renders are driven explicitly below
  setTimeout,
  URL,
  Blob: function () {},
  navigator: {},
  confirm: () => true,
});
context.window = context;

vm.runInContext(scripts[0], context, { filename: "filtering_report.html" });

// The page's top-level bindings live in the context's global lexical scope
context.__choices = choices;
context.__summary = null;
const selection = vm.runInContext(
  `
    (() => {
        const c = __choices;
        for (const [id, s] of Object.entries(c.samples || {})) {
            const st = state.perSample[id];
            if (!st) throw new Error("no such sample in the report: " + id);
            for (const k of ["maxMito", "maxDoublet", "maxAlpha", "minMedianUmis", "minMaxLfc", "minFcGenes"]) {
                if (k in s) st[k] = s[k];
            }
            if (s.blacklist) st.blacklist = new Set(s.blacklist);
            Object.assign(st.cells, s.cells || {});
            const g = Object.assign({}, c.genes || {}, s.genes || {});
            if ("minUmis" in g) st.genes.minUmis = g.minUmis;
            if (g.pfam) st.genes.pfam = new Set(g.pfam);
            if (g.pfamKeep) st.genes.pfamKeep = new Set(g.pfamKeep);
            if ("manual" in g) st.genes.manual = g.manual;
            st.set = { cells: true, metacells: true, genes: true };
        }

        // The summary panel and every tab render without throwing on these choices, the
        // co-expression views and the metacell map's colourings included
        renderSummary();
        for (const tab of ["cells", "metacells", "genes", "export"]) { state.tab = tab; renderActive(); }
        for (const axes of [["mito_pct", "max_lfc"], ["median_umis", "mito_pct"]]) {
            _qcAxes.splice(0, 2, ...axes);
            for (const by of ["x", "y", "gene", "status"]) { _colourBy = by; state.tab = "metacells"; renderActive(); }
        }
        // Every sample's cell scatter under every colouring it offers (the published list and its
        // annotations among them) renders; the traces each draws are kept, named, for the checks
        const colourings = {};
        const shownSample = state.sample, shownColour = _xy.a.c;
        for (const s of okSamples) {
            if (!s.cells) continue;
            state.sample = s.id;
            colourings[s.id] = {};
            const keys = CELL_COLOURINGS.filter(([, , ok]) => ok(s))
                .concat(typeof publishedColourings === "function" ? publishedColourings(s) : []).map(([k]) => k);
            for (const k of keys) {
                _xy.a.c = k; state.tab = "cells"; renderActive();
                colourings[s.id][k] = (document.getElementById("plot-cxy-a")._data || [])
                    .filter(t => t.type === "scattergl").map(t => t.name);
            }
            const card = document.getElementById("plot-cpublished")._data;
            colourings[s.id]._published_card = card && typeof publishedKey === "function" && s.cells.published
                ? card.map(t => ({ name: t.name, y: t.y, x: t.x })) : null;
            // The listed cells not called: those the UMI histogram's overlay counts, and the
            // per-annotation card's bars
            const umiOverlay = (document.getElementById("plot-cumi")._data || []).find(t => t.name === "listed cells not called");
            const perCategory = document.getElementById("plot-cpubcat")._data;
            colourings[s.id]._missed = s.cells.published_missed ? {
                umi_overlay: umiOverlay ? umiOverlay.y.slice(0, -1).reduce((a, v) => a + (v || 0), 0) : 0,
                per_category: perCategory && !document.getElementById("panel-cpubcat").classList.contains("hidden")
                    ? perCategory.map(t => ({ name: t.name, y: t.y, x: t.x })) : null,
            } : null;
        }
        state.sample = shownSample; _xy.a.c = shownColour;

        // A selected domain narrows the heatmap's genes to its own, and lets go of an open gene it leaves out
        _gene = { u: current().universe, j: geneOrder(current())[0] };
        state.tab = "genes"; renderActive();
        _domain = { u: current().universe, d: D.domains.indexOf("PF00125") };
        renderActive();
        const inDomain = selectedGene(current());
        if (inDomain != null && !listedGenes(current()).includes(inDomain)) throw new Error("the co-expression left the selected domain");
        _domain = null;
        _gene = null;
        __summary = {
            colourings,
            settings: ["cells", "metacells", "genes"].map(l => document.getElementById("settings-" + l).innerHTML).join(""),
            totals: document.getElementById("totals-table").innerHTML,
            stats: document.getElementById("stats-table").innerHTML,
        };

        const sel = buildSelection();
        // A selection loaded back must restore the same choices
        const reloaded = loadSelection(JSON.parse(JSON.stringify(sel)));
        if (reloaded.problems.length) throw new Error("reload problems: " + reloaded.problems.join("; "));
        const again = buildSelection();
        again.created = sel.created;
        if (JSON.stringify(again) !== JSON.stringify(sel)) throw new Error("selection changed after a reload");

        // The plots are the threshold handles: replay drags of the mito line on the QC plot
        // (one across, one along) and of a size line (log axis, data units), a drag of the rank
        // plot's line (log axis, data units) and a click on a gene-histogram bar, then the two
        // lines of the UMIs-per-cell histogram (log10 axis). Done after the selection is built,
        // so they do not change it; on S1_starsolo, whose mito threshold is on.
        const fire = (id, event, payload) => {
            const h = document.getElementById(id)._handlers[event];
            if (!h) throw new Error("no " + event + " handler on " + id);
            h(payload);
        };

        // The published card's bars, on each sample with a list, its rules put back after: a
        // click excludes or keeps a group, the box follows; in a pooled group, clicking the
        // member without a list keeps its cells
        const publishedClicks = {}, clickSample = state.sample, clickTab = state.tab;
        for (const s of okSamples) {
            if (!s.cells || !s.cells.published || typeof togglePublishedGroup !== "function") continue;
            state.sample = s.id; state.tab = "cells";
            const r = cstate();
            const saved = JSON.stringify(r);
            const label = (name) => PUBLISHED_CATS.find(c => c[3] === name)[1];
            const box = document.getElementById("cpublished");
            const click = (name) => { fire("plot-cpublished", "plotly_click", { points: [{ y: label(name) }] }); renderActive(); };
            const out = () => cellsWith(cellLevelCalls(s, sstate()), CELL_BIT.not_published);
            const clicks = {};
            r.onlyPublished = true; r.publishedGroups = null; renderActive();
            if (s.cells.published.some(v => v == null)) {
                click("no_list");
                clicks.no_list_kept = out();
            } else {
                click("unlisted");
                clicks.unlisted_off = cstate().publishedGroups.slice();
                clicks.box_off = box.checked;
                click("listed"); click("unlisted");
                clicks.listed_on = cstate().publishedGroups.slice();
                clicks.excluded_listed = out() - s.cells.published.filter(v => v === 0).length;
                click("listed");
                clicks.back = cstate().publishedGroups.slice();
                clicks.box_on = box.checked;
            }
            publishedClicks[s.id] = clicks;
            const back = JSON.parse(saved);
            for (const k of Object.keys(r)) if (!(k in back)) delete r[k];
            Object.assign(r, back);
        }
        state.sample = clickSample; state.tab = clickTab; renderActive();
        __summary.published_clicks = publishedClicks;
        // The QC plot's shape of a threshold's line, on the axis it is drawn along
        const qcShape = (rule, axis) => {
            const i = document.getElementById("plot-qc")._lines.findIndex(l => l.rule === rule && l.axis === axis);
            if (i < 0) throw new Error("no " + axis + " line of " + rule + " on the QC plot");
            return (end) => "shapes[" + i + "]." + end;
        };
        const firstSample = state.sample;
        state.sample = "S1_starsolo";
        sstate().minCells = 2;
        // Mito across and size along; then mito along
        const qcAxes = _qcAxes.slice();
        _qcAxes.splice(0, 2, "mito_pct", "n_cells");
        state.tab = "metacells"; renderActive();
        let sh = qcShape("maxMito", "x");
        fire("plot-qc", "plotly_relayout", { [sh("x0")]: 12.34, [sh("x1")]: 12.38, [sh("y0")]: 0.2 });
        const mito = sstate().maxMito;
        renderActive();
        sh = qcShape("minCells", "y");
        fire("plot-qc", "plotly_relayout", { [sh("y0")]: 4, [sh("y1")]: 9, [sh("x0")]: 0.5, [sh("x1")]: 0.5 });
        const size = sstate().minCells;
        _qcAxes.splice(0, 2, "median_umis", "mito_pct");
        renderActive();
        sh = qcShape("maxMito", "y");
        fire("plot-qc", "plotly_relayout", { [sh("y0")]: 15.0, [sh("y1")]: 15.2, [sh("x0")]: 0.3 });
        const mitoAlong = sstate().maxMito;
        Object.assign(sstate(), { maxMito: mito, minCells: null });
        _qcAxes.splice(0, 2, ...qcAxes);
        state.tab = "genes"; renderActive();
        fire("plot-rank", "plotly_relayout", { "shapes[0].y0": 50, "shapes[0].y1": 50 });
        const rank = gstate().minUmis;
        fire("plot-genehist", "plotly_click", { points: [{ x: 2 }] });
        const click = gstate().minUmis;
        Object.assign(cstate(), { minUmis: 10, maxUmis: 1000 });
        state.tab = "cells"; renderActive();
        fire("plot-cumi", "plotly_relayout", { "shapes[1].x0": 2, "shapes[1].x1": 2 });
        renderActive();
        fire("plot-cumi", "plotly_relayout", { "shapes[0].x0": 1.5, "shapes[0].x1": 1.5 });
        __summary.drag = { mito, mitoAlong, size, rank, click, cellMin: cstate().minUmis, cellMax: cstate().maxUmis };

        // What a setting excludes is not offered for blacklisting, by any route: M1.2 fails the
        // mito threshold, GENE011 the minimum UMIs. A kept metacell still can be.
        const before = { black: [...sstate().blacklist], manual: gstate().manual };
        markMetacells(["M1.2"], "add");
        markMetacells(["M1.2"], "toggle");
        markGene(D.universes[current().universe].ids.indexOf("GENE011"), true);
        const blocked = { metacell: !sstate().blacklist.has("M1.2"), gene: gstate().manual === before.manual };
        markMetacells(["M2.3"], "toggle");
        blocked.kept_allowed = sstate().blacklist.has("M2.3");
        sstate().blacklist = new Set(before.black);

        // The gene table's search takes a regular expression, field by field, and "Blacklist
        // matching" lists the kept genes it matches: ^gapdh$ is Gapdh (GENE002) alone; ^ge also
        // matches GENE001 and GENE011 and the rest by id, but those two are excluded already
        document.getElementById("gene-filter").value = "^gapdh$";
        state.tab = "genes"; renderActive();
        document.getElementById("gene-black-matching").onclick();
        blocked.matching = splitList(gstate().manual).filter(id => !splitList(before.manual).includes(id));
        gstate().manual = before.manual;
        document.getElementById("gene-filter").value = "^ge";
        renderActive();
        blocked.matching_skips_excluded = !_geneMatches.some(j => ["GENE001", "GENE011"].includes(D.universes[current().universe].ids[j]));
        document.getElementById("gene-filter").value = "";
        __summary.blocked = blocked;

        // Co-expression, on S1_starsolo: its two kept metacells are too few, so every real one
        // counts. With no gene open the genes by total UMIs show in the curve's place; with one,
        // its curve, whose cut-off lines drag (clamped to -1..1, to 0.01); a curve point, a top
        // gene's bar and a heatmap square (its row) each open their gene; r agrees with a
        // direct Pearson; a top gene's share over one metacell is its CP10k there; and
        // "Blacklist correlated" adds kept genes only.
        const s1 = current();
        _gene = null;
        state.tab = "genes"; renderActive();
        const views = { default_none: selectedGene(s1) === null
            && !document.getElementById("generank-view").classList.contains("hidden")
            && document.getElementById("gene-view").classList.contains("hidden") };
        _gene = { u: s1.universe, j: geneOrder(s1)[0] };
        renderActive();
        // The total UMIs stay, over the open gene's curve
        views.gene_open = !document.getElementById("generank-view").classList.contains("hidden")
            && !document.getElementById("gene-view").classList.contains("hidden");
        fire("plot-curve", "plotly_relayout", { "shapes[0].y0": 0.456, "shapes[0].y1": 0.456 });
        const coexp = { cut: _corrMin, fallback: corrMetacells(s1, metacellCalls(s1, sstate())).fallback };
        fire("plot-curve", "plotly_relayout", { "shapes[0].y0": 1.7, "shapes[0].y1": 1.7 });
        coexp.clamped = _corrMin;
        fire("plot-curve", "plotly_relayout", { "shapes[0].y0": 0.333, "shapes[0].y1": 0.333 });
        coexp.curve_cut = _corrMin;
        // The band's upper end drags too (index 1); the lower end pushes it up when it passes it
        fire("plot-curve", "plotly_relayout", { "shapes[1].y0": 0.95, "shapes[1].y1": 0.95 });
        const upper = _corrMax;
        fire("plot-curve", "plotly_relayout", { "shapes[0].y0": 0.99, "shapes[0].y1": 0.99 });
        coexp.band = upper === 0.95 && _corrMin === 0.99 && _corrMax === 0.99;
        _corrMax = 1;
        renderActive();
        const curve = document.getElementById("plot-curve")._corr;
        fire("plot-curve", "plotly_click", { points: [{ curveNumber: 0, pointIndex: 1 }] });
        coexp.curve_open = _gene.j === curve[1].j;
        _corrMin = 0;
        renderActive();
        const idx = s1.expression.mc;
        const P = logProfiles(s1);
        const top = correlatedWith(s1, selectedGene(s1), idx)[0];
        const pearson = (x, y) => {
            const mx = x.reduce((a, v) => a + v, 0) / x.length, my = y.reduce((a, v) => a + v, 0) / y.length;
            let sxy = 0, sxx = 0, syy = 0;
            x.forEach((v, t) => { sxy += (v - mx) * (y[t] - my); sxx += (v - mx) ** 2; syy += (y[t] - my) ** 2; });
            return sxy / Math.sqrt(sxx * syy);
        };
        const direct = pearson(idx.map(i => P.rows[P.index.get(selectedGene(s1))][i]), idx.map(i => P.rows[P.index.get(top.j)][i]));
        coexp.pearson = Math.abs(direct - top.r) < 1e-4;
        const hm = document.getElementById("plot-coexp")._genes;
        fire("plot-coexp", "plotly_click", { points: [{ curveNumber: 1, x: 0, y: 1 }] });
        coexp.heatmap = _gene.j === hm[1];
        fire("plot-coexp", "plotly_click", { points: [{ curveNumber: 0, x: 1.5, y: 2 }] });
        coexp.heatmap = coexp.heatmap && _gene.j === hm[2];
        // The strip's finder opens a gene by name: Gapdh is GENE002
        const pick = document.getElementById("gene-pick");
        pick.value = "Gapdh";
        pick.onchange({ target: pick });
        coexp.pick = D.universes[s1.universe].ids[selectedGene(s1)] === "GENE002" && pick.value === "";
        // ... and selects a domain by its name, or by an expression only one domain matches; one
        // several match stays in the field as the domains' filter
        const domainPick = (text) => {
            _domain = null;
            pick.value = text;
            pick.onchange({ target: pick });
            return _domain ? D.domains[_domain.d] : pick.value;
        };
        coexp.pick = coexp.pick && domainPick("Ribosomal_L3") === "Ribosomal_L3" &&
                     domainPick("^riboso") === "Ribosomal_L3" && domainPick(".") === ".";
        pick.value = "";
        _domain = null;
        // The gene table's top co-expressed genes are the curve's first ones, in a column of their own
        const tableTop = topCoexpressed(s1, idx);
        coexp.table = [...tableTop.keys()].every(j => {
            const c = correlatedWith(s1, j, idx);
            return tableTop.get(j).map(x => x.j).join() === c.slice(0, 3).map(x => x.j).join();
        }) && document.getElementById("gene-table").innerHTML.includes("Top co-expressed");
        // The selected domain's head over the genes it lists: S1_starsolo blacklists Ribosomal_L3,
        // whose button takes it off the blacklist and puts it back
        _domain = { u: s1.universe, d: D.domains.indexOf("Ribosomal_L3") };
        renderActive();
        const domButton = document.getElementById("dom-toggle");
        const domBefore = domButton.textContent;
        domButton.onclick();
        const off = !gstate().pfam.has("Ribosomal_L3");
        renderActive();
        const domAfter = domButton.textContent;
        domButton.onclick();
        coexp.domain = domBefore === "Remove from blacklist" && off && domAfter === "Blacklist domain" && gstate().pfam.has("Ribosomal_L3");
        _domain = null;
        renderActive();
        // A bar is the gene's mean share of a metacell's UMIs, and its UMIs in those metacells:
        // over one metacell its CP10k there; over two, the mean of the two
        const near = (a, b) => Math.abs(a - b) <= 1e-4 * Math.max(1, Math.abs(b));
        // A domain picked lets go of a gene it leaves out: the module is of the heatmap's first gene
        _gene = { u: s1.universe, j: hm[0] };
        renderActive();
        const one = metacellFractions(s1, [idx[0]]).get(hm[0]), cp10k = geneProfile(s1, hm[0])[idx[0]];
        const two = metacellFractions(s1, idx.slice(0, 2)).get(hm[0]), cp10kB = geneProfile(s1, hm[0])[idx[1]];
        const mcUmis = s1.metacells.umis;
        coexp.shares = near(one.pct, cp10k / 100) && near(two.pct, (cp10k + cp10kB) / 200)
            && near(two.umis, (cp10k * mcUmis[idx[0]] + cp10kB * mcUmis[idx[1]]) / 1e4);
        renderActive();
        const keptBefore = geneCalls(s1).reasons.map((r, j) => r.length ? null : D.universes[s1.universe].ids[j]).filter(Boolean);
        const manualBefore = gstate().manual;
        document.getElementById("corr-black-module").onclick();
        const added = splitList(gstate().manual).filter(id => !splitList(manualBefore).includes(id));
        coexp.module = added.length > 0 && added.every(id => keptBefore.includes(id));
        // ... and, with none of them kept any more, the button takes them off the blacklist again
        renderActive();
        const removeText = document.getElementById("corr-black-module").textContent;
        document.getElementById("corr-black-module").onclick();
        coexp.module = coexp.module && removeText.startsWith("Remove") &&
            added.every(id => !splitList(gstate().manual).includes(id));
        gstate().manual = manualBefore;
        // A gene let go from the strip stays let go, a domain selected or not: the card asks for
        // one, nothing is offered for blacklisting, and the metacell map still draws
        _gene = { u: s1.universe, j: null };
        renderActive();
        const none = selectedGene(s1) === null && document.getElementById("nav-gene").innerHTML.startsWith("none") &&
            !_corrModule.length && document.getElementById("corr-empty").textContent.startsWith("Click a gene");
        _domain = { u: s1.universe, d: D.domains.indexOf("PF00125") };
        renderActive();
        coexp.deselect = none && selectedGene(s1) === null;
        // A plot cleared loses its listeners (Plotly.purge), so it binds them again when drawn:
        // the curve, cleared with no gene, takes drags and clicks once a gene is open again
        const cleared = document.getElementById("plot-curve")._bound === false;
        _domain = null;
        _gene = { u: s1.universe, j: geneOrder(s1)[0] };
        renderActive();
        coexp.rebind = cleared && document.getElementById("plot-curve")._bound === true;
        _domain = null;
        state.tab = "metacells"; renderActive(); state.tab = "genes";
        _gene = null; _corrMin = 0.8; _corrMax = 1;
        __summary.coexp = coexp;

        // The genes by total UMIs, with no gene open: the heatmap's genes circled; a box over
        // some genes narrows the heatmap to them and the domains to theirs (their shares of the
        // selected genes' UMIs), and Reset gives every gene back. A finder expression lists the
        // genes of every domain it matches in the heatmap.
        state.tab = "genes"; renderActive();
        const hmGenes = () => document.getElementById("plot-coexp")._genes || [];
        const rankTraces = () => document.getElementById("plot-generank")._data || [];
        const circled = rankTraces().filter(t => t.name.startsWith("in the heatmap")).flatMap(t => t.customdata);
        views.highlight = circled.length > 0 && JSON.stringify(circled.slice().sort()) === JSON.stringify(hmGenes().slice().sort());
        const U1 = D.universes[s1.universe];
        const pickedIds = geneOrder(s1).filter(j => (s1.genes.total_umi[j] || 0) > 0).slice(1, 6);
        fire("plot-generank", "plotly_selected", { points: pickedIds.map(j => ({ customdata: j })) });
        renderActive();
        const pickedSet = new Set(pickedIds);
        const pickedDomains = new Set(pickedIds.flatMap(j => U1.pfam[j]));
        const listedStats = listedDomainStats(s1);
        const pickedUmis = pickedIds.reduce((a, j) => a + (s1.genes.total_umi[j] || 0), 0);
        views.range = hmGenes().length > 0 && hmGenes().every(j => pickedSet.has(j))
            && listedGenes(s1).every(j => pickedSet.has(j))
            && [...listedStats.stats.keys()].every(d => pickedDomains.has(d)) && listedStats.total === pickedUmis
            && document.getElementById("nav-range").innerHTML.startsWith(pickedIds.length + " genes selected");
        document.getElementById("generank-reset").onclick();
        renderActive();
        views.reset = selectedRange(s1) === null && listedDomainStats(s1) === cachedDomainStats(s1)
            && listedGenes(s1).length === geneOrder(s1).length;
        const finder = document.getElementById("gene-pick");
        finder.value = "^ribosom";
        renderActive();
        const ribo = new Set([...cachedDomainStats(s1).stats.entries()]
            .filter(([d, e]) => e.umis > 0 && /^ribosom/i.test(D.domains[d])).flatMap(([, e]) => e.members));
        views.regex = ribo.size > 0 && listedGenes(s1).length === ribo.size && listedGenes(s1).every(j => ribo.has(j))
            && hmGenes().every(j => ribo.has(j)) && /matching domain/.test(document.getElementById("coexp-title").textContent);
        finder.value = "";
        renderActive();
        // A gene clicked on the metacell tab colours the map, and opens nothing on the gene tab;
        // a gene opened there afterwards colours the map instead
        _gene = null;
        const [ga, gb] = geneOrder(s1).filter(j => geneProfile(s1, j)).slice(0, 2);
        showGeneOnMap(ga);
        state.tab = "genes"; renderActive();
        views.map_apart = selectedGene(s1) === null && mapGene(s1) === ga;
        _gene = { u: s1.universe, j: gb };
        views.map_apart = views.map_apart && mapGene(s1) === gb;
        _gene = null; _mapGene = null; _colourBy = "x";
        renderActive();
        __summary.gene_views = views;

        // The cell scatter counts the cells in its window: all at first, then those inside a
        // zoomed range, as plotted (log10 of a count)
        state.tab = "cells"; renderActive();
        const cxy = document.getElementById("plot-cxy-a");
        const all = cellsInView(cxy);
        const v = cxy._view;
        const xsIn = v.xs.filter(x => x != null).sort((a, b) => a - b), ysIn = v.ys.filter(y => y != null).sort((a, b) => a - b);
        const xr = [xsIn[0], xsIn[Math.floor(xsIn.length / 2)]], yr = [ysIn[0], ysIn[ysIn.length - 1]];
        cxy._fullLayout = { xaxis: { range: xr }, yaxis: { range: yr } };
        const zoomed = cellsInView(cxy);
        let inWindow = 0;
        for (let i = 0; i < v.n; i++) {
            if (v.xs[i] != null && v.ys[i] != null && v.xs[i] >= xr[0] && v.xs[i] <= xr[1] && v.ys[i] >= yr[0] && v.ys[i] <= yr[1]) inWindow++;
        }
        updateInView(cxy);
        __summary.in_view = { all_inside: all.inside === all.shown, shown: all.shown, zoomed: zoomed.inside, direct: inWindow,
                              text: cxy._inViewText };
        delete cxy._fullLayout;

        // The QC plot under each colouring a sample offers, by its traces' names; each sample's
        // metacells' published annotation (the most common category of its cells); and the
        // marker heatmap in either view
        const qcCol = {}, annotation = {}, heatFc = {}, qcLegend = {};
        for (const s of okSamples) {
            if (!s.metacells) continue;
            state.sample = s.id;
            state.tab = "metacells";
            qcCol[s.id] = {};
            renderActive();
            for (const [k] of qcColourings(s, MC_METRICS.filter(q => q.ok(s)).map(q => ({ q })))) {
                _qcColour = k; renderActive();
                qcCol[s.id][k] = (document.getElementById("plot-qc")._data || []).map(t => t.name);
            }
            _qcColour = "status";
            // A legend entry hidden stays hidden through a redraw, and shows again once clicked back
            renderActive();
            const qcEl = document.getElementById("plot-qc");
            const first = legendName(qcEl._data[0].name);
            const hidden = legendHidden("plot-qc", "status");
            hidden.add(first); renderActive();
            const hiddenNow = (qcEl._data.find(t => legendName(t.name) === first) || {}).visible;
            hidden.delete(first); renderActive();
            qcLegend[s.id] = hiddenNow === "legendonly" && (qcEl._data.find(t => legendName(t.name) === first) || {}).visible !== "legendonly";
            annotation[s.id] = {};
            for (const col of annotationColumns(s)) {
                const a = metacellAnnotation(s, col);
                annotation[s.id][col] = Object.fromEntries(s.metacells.id.map((id, i) =>
                    [id, [a.perMetacell[i].code == null ? null : a.categories[a.perMetacell[i].code], a.perMetacell[i].purity]]));
            }
            if (!s.expression) continue;
            const lfc = heatmapData(s, { mode: "lfc", n: 5, fcMin: 2, fcClip: 6 });
            // The fold-change view, in the enrichment view's clustered order
            const fc = heatmapData(s, { mode: "fc", n: 2, fcMin: 1.5, fcClip: 6 });
            const fcc = fc;
            const ann = fc.ann;
            const v0 = fc.rows.length ? Array.from(fc.value(0)) : [];
            heatFc[s.id] = {
                annotated: !!ann, rows: fc.rows.length,
                per_category_max: fc.rowGroup ? Math.max(0, ...Object.values(fc.rowGroup.reduce((a, g) => (a[g] = (a[g] || 0) + 1, a), {}))) : null,
                // Without an annotation the fold-change view keeps the enrichment view's rows and columns
                same_as_lfc: JSON.stringify([fc.rows, fc.cols]) === JSON.stringify([lfc.rows, lfc.cols]),
                // Clustered: the enrichment view's columns as they are, each row at or after the
                // one above in the column it peaks in
                clustered_cols: JSON.stringify(fcc.cols) === JSON.stringify(lfc.cols),
                clustered_diagonal: (() => {
                    const peak = fcc.rows.map(j => { const p = geneProfile(s, j); let b = 0;
                        fcc.cols.forEach((i, c) => { if (p[i] > p[fcc.cols[b]]) b = c; }); return b; });
                    return peak.every((v, k) => k === 0 || v >= peak[k - 1]);
                })(),
                // A fold change is over the gene's median over the real metacells, worked out here
                fc_direct: !fc.rows.length || (() => {
                    const prof = geneProfile(s, fc.rows[0]);
                    const med = median(s.metacells.id.map((_, i) => i).filter(i => !s.metacells.pseudo[i]).map(i => prof[i]));
                    return v0.every((x, c) => Math.abs(x - (prof[fc.cols[c]] + MARKER_EPS) / (med + MARKER_EPS)) <= 1e-4 * Math.max(1, x));
                })(),
            };
            _heat.mode = "fc"; renderActive();
            // A click anywhere in a metacell's column blacklists it, a second takes it off; a
            // shift-click after a click does the same to every metacell in between, leaving
            // alone those a setting excludes
            if (ann) {
                const hel = document.getElementById("plot-heatmap");
                const st = sstate();
                const ids = hel._ids;
                const index = new Map(s.metacells.id.map((id, i) => [id, i]));
                const free = (c) => !filteredBy(metacellCalls(s, st), index.get(ids[c])).length;
                const blBefore = [...st.blacklist];
                const c0 = ids.findIndex((id, c) => free(c) && !st.blacklist.has(id));
                // The far end free too, so a click there blacklists it
                let c1 = Math.min(ids.length - 1, c0 + 6);
                while (c1 > c0 && !free(c1)) c1--;
                const range = ids.slice(c0, c1 + 1);
                const freeIn = range.map((_, k) => free(c0 + k));
                heatColumnClick(c0, false);
                const one = st.blacklist.has(ids[c0]) && st.blacklist.size === blBefore.length + 1;
                heatColumnClick(c1, true);
                const added = range.every((id, k) => st.blacklist.has(id) === (freeIn[k] || blBefore.includes(id)));
                heatColumnClick(c0, false);
                heatColumnClick(c1, true);
                const removed = range.every(id => !st.blacklist.has(id));
                // Backwards from the far end: a click there, then a shift-click on the near one
                heatColumnClick(c1, false);
                heatColumnClick(c0, true);
                const backwards = range.every((id, k) => st.blacklist.has(id) === freeIn[k]);
                st.blacklist.clear();
                blBefore.forEach(id => st.blacklist.add(id));
                heatFc[s.id].strip_click = one && added && removed && backwards && freeIn.some(Boolean);
                heatFc[s.id].range_click = { one, added, removed, backwards, n: range.length, free: freeIn.filter(Boolean).length };
            }
            _heat.mode = "lfc"; renderActive();
        }
        state.sample = firstSample;
        __summary.qc_colourings = qcCol;
        __summary.qc_legend = qcLegend;
        __summary.annotation = annotation;
        __summary.heatmap_fc = heatFc;

        // Per sample with per-cell data: the metacells' per-caller doublet shares, whitelist share
        // and cells filtered, each checked against a direct count; the UMIs card's raw barcodes;
        // the UMAP's cells behind the metacells, which a lasso leaves alone; the heatmap's strip
        // of cells filtered; the co-expression bars' sum
        const newViews = {};
        for (const s of okSamples.filter(x => x.cells)) {
            state.sample = s.id;
            const st = sstate();
            const keep = { minUmis: st.cells.minUmis, maxCellsFiltered: st.maxCellsFiltered };
            st.cells.minUmis = quantile(s.cells.umis, 0.3);
            state.tab = "cells"; renderActive();
            const cumi = document.getElementById("plot-cumi")._data;
            state.tab = "metacells"; renderActive();
            const calls = metacellCalls(s, st), ms = calls.stats, cc = calls.cells, C = s.cells;
            const v = { per_caller: true, filtered: true, whitelist: true };
            s.metacells.id.forEach((_, g) => {
                let ev = 0, sc = 0, sd = 0, both = 0, all = 0, out = 0, withList = 0, listed = 0;
                for (let i = 0; i < C.group.length; i++) {
                    if (C.group[i] !== g) continue;
                    all++;
                    if (cc.mask[i]) { out++; continue; }
                    const b = C.doublet_callers ? C.doublet_callers[i] : null;
                    if (b != null) { ev++; if (b & 1) sc++; if (b & 2) sd++; if (b === 3) both++; }
                    if (C.published && C.published[i] != null) { withList++; if (C.published[i] === 1) listed++; }
                }
                const same = (a, b) => (a == null && b == null) || (a != null && b != null && Math.abs(a - b) < 1e-9);
                if (C.doublet_callers && !(same(ms.doublet_scrublet_pct[g], ev ? 100 * sc / ev : null)
                    && same(ms.doublet_scdbl_pct[g], ev ? 100 * sd / ev : null)
                    && same(ms.doublet_both_pct[g], ev ? 100 * both / ev : null))) v.per_caller = false;
                if (!same(ms.filtered_pct[g], all ? 100 * out / all : null) || ms.n_all[g] !== all) v.filtered = false;
                if (C.published && !same(ms.whitelist_pct[g], withList ? 100 * listed / withList : null)) v.whitelist = false;
            });
            // A threshold on the cells filtered excludes exactly the metacells above it
            st.maxCellsFiltered = 10;
            const c2 = metacellCalls(s, st);
            v.filtered_rule = s.metacells.id.every((_, g) => s.metacells.pseudo[g] || c2.stats.n_cells[g] === 0 ||
                c2.reasons[g].includes("cells_filtered") === (c2.stats.filtered_pct[g] > 10));
            v.raw_background = !C.raw_umi_hist || (cumi[0].name === "raw barcodes" && cumi[0].type === "scatter");
            const scat = document.getElementById("plot-scatter");
            v.umap_cells = !scat._data || !scat._data.length || scat._data[0].name !== "cells"
                ? null : { n: scat._data[0].x.length, hover: scat._data[0].hoverinfo };
            if (scat._handlers && scat._handlers.plotly_selected) {
                const before = [...st.blacklist].sort().join();
                scat._handlers.plotly_selected({ points: [{ curveNumber: 0, customdata: undefined }] });
                v.lasso_ignores_cells = [...st.blacklist].sort().join() === before;
            }
            const hel = document.getElementById("plot-heatmap");
            v.heat_strips = hel._strips;
            // The strip of cells filtered, and its key, only while the cell level filters a cell
            // of a metacell shown: with the cut above, and with the sample's own settings again
            const stripShown = (calls) => {
                const want = !!(calls.cells && hel._ids && s.metacells.id.some((id, i) =>
                    hel._ids.includes(id) && calls.stats.n_filtered[i] > 0));
                const has = !!(hel._data || []).find(t => t.yaxis === "y5");
                const key = document.getElementById("heat-key").innerHTML.includes("Cells filtered");
                return { want, has, key };
            };
            const withCut = stripShown(calls);
            v.heat_filtered_strip = withCut.want && withCut.has && withCut.key;
            state.tab = "genes"; renderActive();
            const sum = document.getElementById("plot-coexp")._sum;
            v.coexp_sum = !!sum && sum.genes > 0 && sum.share > 0 && sum.umis > 0 && sum.umis <= sum.of * (1 + 1e-9);
            Object.assign(st.cells, { minUmis: keep.minUmis });
            st.maxCellsFiltered = keep.maxCellsFiltered;
            // Nothing filtered at the cell level at all: no strip, no key
            const cellsKeep = JSON.stringify(st.cells);
            Object.assign(st.cells, defaultCellState());
            state.tab = "metacells"; renderActive();
            const none = stripShown(metacellCalls(s, st));
            Object.assign(st.cells, JSON.parse(cellsKeep));
            state.tab = "metacells"; renderActive();
            const own = stripShown(metacellCalls(s, st));
            v.heat_strip_iff_filtered = none.has === none.want && none.key === none.want && own.has === own.want && own.key === own.want;
            v.heat_strip_none = none;
            newViews[s.id] = v;
        }
        state.sample = firstSample;
        state.tab = "metacells"; renderActive();
        __summary.views = newViews;
        state.sample = firstSample;

        // The marker heatmap's columns: average linkage lays out three groups planted at
        // interleaved positions (i % 3) as three runs, and each sample's columns are its real
        // metacells, clustered, in some order; the strip's clicks map back through the same order
        const n = 30, dist = new Float32Array(n * n);
        for (let p = 0; p < n; p++) {
            for (let q = p + 1; q < n; q++) dist[p * n + q] = dist[q * n + p] = (p % 3 === q % 3 ? 0.1 : 0.9) + 0.001 * ((p * 7 + q * 13) % 10);
        }
        const planted = averageLinkageOrder(Float32Array.from(dist), n, (p, q) => dist[p * n + q]);
        const heatmap = { planted_runs: planted.map(i => i % 3).filter((g, k, a) => k === 0 || g !== a[k - 1]).length,
                          planted_all: [...planted].sort((a, b) => a - b).every((v, k) => v === k), samples: {} };
        for (const s of D.samples.filter(s => s.metacells && s.expression)) {
            const H = heatmapData(s);
            const real = s.metacells.id.filter((_, i) => !s.metacells.pseudo[i]);
            heatmap.samples[s.id] = { clustered: H.clustered,
                                      same_set: JSON.stringify(H.cols.map(i => s.metacells.id[i]).sort()) === JSON.stringify(real.slice().sort()) };
        }
        __summary.heatmap = heatmap;

        // A pending level keeps its sample out of the selection, and the export table says so
        const ids = Object.keys(sel.samples);
        state.perSample[ids[1]].set.genes = false;
        const withPending = Object.keys(buildSelection().samples);
        state.tab = "export"; renderActive();
        const exportTable = document.getElementById("export-table").innerHTML;

        // Opening a level's tab with a sample selected applies that level, and only that one
        state.perSample[ids[1]].set = { cells: false, metacells: false, genes: false };
        state.sample = ids[1];
        showTab("genes");
        const visited = Object.assign({}, state.perSample[ids[1]].set);

        // "Apply settings to all samples" copies the selected sample's settings to every sample
        // and applies them; each keeps its own blacklists
        state.sample = ids[0];
        Object.assign(sstate(), { maxMito: 33 });
        gstate().minUmis = 7;
        // The pseudo-groups copy with the settings; the metacells and genes blacklisted stay the sample's own
        const own = (st) => [...st.blacklist].filter(id => !PSEUDO_GROUPS.includes(id));
        const black = { cells: own(state.perSample[ids[1]]), genes: state.perSample[ids[1]].genes.manual };
        applyToAll();
        const other = state.perSample[ids[1]];
        __summary.flow = {
            with_pending: withPending, export_pending: (exportTable.match(/>pending</g) || []).length, visited,
            applied: { maxMito: other.maxMito, minUmis: other.genes.minUmis, set: other.set,
                       kept_blacklist: JSON.stringify([own(other), other.genes.manual]) === JSON.stringify([black.cells, black.genes]) },
        };
        return sel;
    })()
`,
  context,
);

if (summaryPath) fs.writeFileSync(summaryPath, JSON.stringify(context.__summary));
process.stdout.write(JSON.stringify(selection, null, 1) + "\n");
