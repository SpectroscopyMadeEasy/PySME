// Interactive coverage map of the NLTE grids (concepts/nlte.md).
// The node states come from PySME itself: nlte_coverage_data.js, written by docs/features/make_figures.py.
(function () {
  "use strict";
  const host = document.getElementById("nlte-coverage");
  const D = window.PYSME_NLTE_COVERAGE;
  if (!host || !D) return;
  const G = D.logg, ng = G.length;
  const state = { safe: false, monh: 0, group: 0 };
  let T = D.teff, nt = T.length;

  const NS = "http://www.w3.org/2000/svg";
  const W = 760, H = 500, M = { l: 48, r: 14, t: 14, b: 42 };
  const X = (t) => M.l + ((8150 - t) / (8150 - 2350)) * (W - M.l - M.r);
  const Y = (g) => M.t + ((g + 0.8) / 6.6) * (H - M.t - M.b);
  const el = (tag, attrs, parent) => {
    const n = document.createElementNS(NS, tag);
    for (const k in attrs) n.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(n);
    return n;
  };
  const html = (tag, cls, parent, text) => {
    const n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    if (parent) parent.appendChild(n);
    return n;
  };

  const row = (label) => {
    const r = html("div", "nc-row", host);
    html("span", "nc-label", r, label);
    const group = html("div", "btn-group", r);
    group.setAttribute("role", "group");
    group.setAttribute("aria-label", label);
    return group;
  };
  const buttons = [];
  const button = (group, text, isOn, set) => {
    const b = html("button", "btn btn-sm nc-btn", group, text);
    b.type = "button";
    b.addEventListener("click", () => { set(); render(); });
    buttons.push([b, isOn]);
  };
  const modes = row("safe_interpolation");
  button(modes, "off (default)", () => !state.safe, () => (state.safe = false));
  button(modes, "on", () => state.safe, () => (state.safe = true));
  // With the option on, the grids differ only in columns that are not covered anyway.
  const grids = row("NLTE grids");
  D.groups.forEach(([label], i) => button(grids, label, () => state.group === i, () => (state.group = i)));
  const allGrids = html("div", "btn-group", grids.parentNode);
  allGrids.setAttribute("role", "group");
  allGrids.setAttribute("aria-label", "NLTE grids");
  button(allGrids, "All elements", () => true, () => {});
  const gridStack = html("div", "nc-stack nc-grid-stack", grids.parentNode);
  gridStack.append(grids, allGrids);
  // Continuous [M/H]: on a grid value one plane of the grid is used, in between the two neighbouring ones.
  const lowestM = D.monh[0], highestM = D.monh[D.monh.length - 1];
  const sliderRow = html("div", "nc-row nc-slider-row", host);
  html("span", "nc-label", sliderRow, "[M/H]");
  const slider = html("div", "nc-slider", sliderRow);
  const input = html("input", "", slider);
  Object.assign(input, { type: "range", min: lowestM, max: highestM, step: 0.05 });
  input.value = state.monh;
  input.setAttribute("aria-label", "[M/H]");
  input.addEventListener("input", () => { state.monh = Number(input.value); render(); });
  const ticks = html("div", "nc-ticks", slider);
  D.monh.forEach((m) => {
    const tick = html("span", "nc-tick", ticks);
    tick.style.left = `calc(8px + (100% - 16px) * ${(m - lowestM) / (highestM - lowestM)})`;
    if (Number.isInteger(m)) html("span", "", tick, String(m));
  });
  const readout = html("span", "nc-readout", sliderRow);

  // Text and legend of both settings lie on top of each other and only one is visible, so that
  // the plot stays at the same height when the setting or [M/H] changes.
  const textStack = html("div", "nc-stack", host);
  const legendStack = html("div", "nc-stack", host);
  const plot = html("div", "nc-plot", host);
  const tip = html("div", "nc-tip", host);
  const hover = (node, message) => {
    node.addEventListener("mousemove", (ev) => {
      tip.textContent = message;
      tip.style.display = "block";
      tip.style.left = Math.min(ev.clientX + 12, window.innerWidth - tip.offsetWidth - 8) + "px";
      tip.style.top = ev.clientY + 14 + "px";
    });
    node.addEventListener("mouseleave", () => (tip.style.display = "none"));
  };

  const icon = (inner) => `<svg width="14" height="14" viewBox="0 0 14 14">${inner}</svg>`;
  const square = (c) => icon(`<rect width="14" height="14" style="fill:var(${c})"/>`);
  const node = icon('<rect x="4" y="4" width="6" height="6" style="fill:var(--c-node)"/>');
  const cross = (c) => icon(`<path d="M3 3L11 11M3 11L11 3" style="stroke:var(${c});stroke-width:1.6"/>`);
  const dot = (c, n) => icon(`<circle cx="7" cy="7" r="6.5" style="fill:var(${c})"/><text x="7" y="10" text-anchor="middle" style="fill:#fff;font-size:9px;font-weight:700">${n}</text>`);
  const dashed = icon('<line x1="0" y1="7" x2="14" y2="7" style="stroke:var(--c-ink);stroke-width:2;stroke-dasharray:5 2"/>');
  const LEGEND = {
    off: [[node, "computed node"], [cross("--c-fill1"), "not computed (b = 1), used as data"], [square("--c-full"), "all corners computed"],
          [square("--c-mixed"), "mixed with b = 1"], [square("--c-only"), "only b = 1"], [dashed, "end of the grid axes"]],
    on: [[node, "computed node"], [dot("--c-fill1", 1), "filled, 1 missing in a row"], [dot("--c-fill2", 2), "filled, 2 in a row"],
         [square("--c-full"), "NLTE, all corners computed"], [square("--c-filled"), "NLTE, using filled nodes"], [dashed, "boundary of NLTE"]],
  };

  const TEXT = {
    off: "Off: every node is used as data, including those where no model was computed (b = 1), and outside the grid axes the coefficients are extrapolated linearly, both quietly. Between two [M/H] planes, the nodes of both are used.",
    on: "On: only computed nodes are used, plus holes of at most 2 missing nodes in a row, filled from their neighbours. Everywhere else the element is computed in LTE, with a warning; nothing is extrapolated. Between two [M/H] planes, a cell is NLTE only if both cover it.",
  };
  const views = [];
  for (const key of ["off", "on"]) {
    const text = html("p", "nc-text", textStack, TEXT[key]);
    const legend = html("div", "nc-legend", legendStack);
    legend.innerHTML = LEGEND[key].map(([i, l]) => `<span>${i}${l}</span>`).join("");
    views.push([text, key === "on"], [legend, key === "on"]);
  }

  function axes(svg) {
    const line = (x1, y1, x2, y2) => el("line", { x1, y1, x2, y2, style: "stroke:var(--c-muted)" }, svg);
    for (let t = 8000; t >= 3000; t -= 1000) {
      line(X(t), H - M.b, X(t), H - M.b + 4);
      el("text", { x: X(t), y: H - M.b + 17, "text-anchor": "middle" }, svg).textContent = t;
    }
    for (let g = 0; g <= 5; g++) {
      line(M.l - 4, Y(g), M.l, Y(g));
      el("text", { x: M.l - 8, y: Y(g) + 4, "text-anchor": "end" }, svg).textContent = g;
    }
    line(M.l, H - M.b, W - M.r, H - M.b);
    line(M.l, M.t, M.l, H - M.b);
    el("text", { x: (M.l + W - M.r) / 2, y: H - 7, "text-anchor": "middle" }, svg).textContent = "Effective temperature (K)";
    const y = (M.t + H - M.b) / 2;
    el("text", { x: 13, y, "text-anchor": "middle", transform: `rotate(-90 13 ${y})` }, svg).textContent = "log g";
  }

  function render() {
    grids.classList.toggle("nc-hidden", state.safe);
    allGrids.classList.toggle("nc-hidden", !state.safe);
    const [elements, lowest] = state.safe ? ["all elements", D.teff[0]] : D.groups[state.group];
    const first = D.teff.indexOf(lowest);
    T = D.teff.slice(first);
    nt = T.length;
    // the planes of the grid that take part at this [M/H]
    let upper = D.monh.findIndex((v) => v >= state.monh - 1e-6);
    const between = Math.abs(D.monh[upper] - state.monh) > 1e-6;
    const planes = between ? [upper - 1, upper] : [upper];
    const rows = planes.map((f) => D.nodes[f].map((r) => r.slice(first)));
    const where = between ? `between ${D.monh[planes[0]]} and ${D.monh[planes[1]]}` : "grid plane";
    readout.textContent = `${state.monh.toFixed(2)} (${where})`;
    const m = between ? `${state.monh.toFixed(2)} (${where})` : D.monh[upper];
    const computed = (g, t) => rows.every((r) => r[g][t] === "c");
    const usable = (g, t) => rows.every((r) => "c12".includes(r[g][t]));
    const missing = (g, t) => Math.max(...rows.map((r) => Number(r[g][t]) || 0));
    plot.textContent = "";
    tip.style.display = "none";
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img",
      "aria-label": `Coverage of the NLTE grids ${elements} at [M/H] = ${m}, safe_interpolation ${state.safe ? "on" : "off"}` }, plot);
    const inside = [];
    for (let g = 0; g < ng - 1; g++) {
      inside.push([]);
      for (let t = 0; t < nt - 1; t++) {
        const corners = [[g, t], [g + 1, t], [g, t + 1], [g + 1, t + 1]];
        const total = 4 * rows.length;
        const nc = rows.reduce((n, r) => n + corners.filter(([a, b]) => r[a][b] === "c").length, 0);
        const covered = corners.every(([a, b]) => usable(a, b));
        inside[g].push(covered);
        let fill, message;
        if (!state.safe) {
          if (nc === total) [fill, message] = ["var(--c-full)", `NLTE from ${total} computed nodes`];
          else if (nc > 0) [fill, message] = ["var(--c-mixed)", `${total - nc} of ${total} corners hold b = 1: mixed into the result quietly`];
          else [fill, message] = ["var(--c-only)", "all corners hold b = 1: the result is b = 1, quietly"];
        } else if (nc === total) [fill, message] = ["var(--c-full)", `NLTE from ${total} computed nodes`];
        else if (covered) [fill, message] = ["var(--c-filled)", "NLTE using filled nodes"];
        else [fill, message] = ["transparent", "not covered: LTE, with a warning"];
        const r = el("rect", { x: X(T[t + 1]), y: Y(G[g]), width: X(T[t]) - X(T[t + 1]) + 0.4, height: Y(G[g + 1]) - Y(G[g]) + 0.4, style: `fill:${fill}`,
          "data-cell": `${g},${first + t}`, "data-covered": covered ? 1 : 0 }, svg);
        hover(r, `Teff ${T[t]}–${T[t + 1]} K, log g ${G[g]}–${G[g + 1]}\n${message}`);
      }
    }
    axes(svg);
    // with the option on, a filled node matters only as a corner of a covered cell
    const used = (g, t) => [[g - 1, t - 1], [g - 1, t], [g, t - 1], [g, t]].some(([a, b]) => inside[a] && inside[a][b]);

    const dash = (x1, y1, x2, y2) => el("line", { x1, y1, x2, y2, "pointer-events": "none", style: "stroke:var(--c-ink);stroke-width:1.6;stroke-dasharray:6 3" }, svg);
    if (!state.safe) {
      const l = X(T[nt - 1]), r = X(T[0]), top = Y(G[0]), bottom = Y(G[ng - 1]);
      dash(l, top, r, top); dash(l, bottom, r, bottom); dash(l, top, l, bottom); dash(r, top, r, bottom);
    } else {
      const isIn = (g, t) => g >= 0 && t >= 0 && g < ng - 1 && t < nt - 1 && inside[g][t];
      for (let g = 0; g < ng; g++) for (let t = 0; t < nt - 1; t++) if (isIn(g - 1, t) !== isIn(g, t)) dash(X(T[t]), Y(G[g]), X(T[t + 1]), Y(G[g]));
      for (let g = 0; g < ng - 1; g++) for (let t = 0; t < nt; t++) if (isIn(g, t - 1) !== isIn(g, t)) dash(X(T[t]), Y(G[g]), X(T[t]), Y(G[g + 1]));
    }

    for (let g = 0; g < ng; g++) for (let t = 0; t < nt; t++) {
      const x = X(T[t]), y = Y(G[g]);
      const mark = (colour, size) => el("path", { d: `M${x - size} ${y - size}L${x + size} ${y + size}M${x - size} ${y + size}L${x + size} ${y - size}`,
        style: `stroke:var(${colour});stroke-width:1.5;fill:none` }, svg);
      let message = null;
      if (computed(g, t)) {
        el("rect", { x: x - 3, y: y - 3, width: 6, height: 6, style: "fill:var(--c-node)" }, svg);
        message = between ? "computed in both planes" : "computed node";
      } else if (!state.safe) {
        mark("--c-fill1", 3);
        message = between ? "not computed in at least one of the two planes: b = 1 used as data" : "not computed: holds b = 1, used as data";
      } else if (usable(g, t) && used(g, t)) {
        const n = missing(g, t);
        el("circle", { cx: x, cy: y, r: 6.2, style: `fill:var(--c-fill${n})` }, svg);
        el("text", { x, y: y + 3.2, "text-anchor": "middle", style: "fill:#fff;font-size:9px;font-weight:700" }, svg).textContent = n;
        message = `not computed${between ? " in at least one of the two planes" : ""}: filled from neighbours (${n} missing in a row)`;
      }
      if (message) hover(el("circle", { cx: x, cy: y, r: 6.5, style: "fill:transparent" }, svg), `Teff ${T[t]} K, log g ${G[g]}, [M/H] ${m}\n${message}`);
    }

    for (const [view, safe] of views) view.classList.toggle("nc-hidden", safe !== state.safe);
    for (const [b, isOn] of buttons) {
      b.classList.toggle("active", isOn());
      b.setAttribute("aria-pressed", String(isOn()));
    }
  }
  render();
})();
