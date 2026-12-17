"use strict";
// Validation and the solved report can describe the same contact. Keep
// its measured error in the inspector and leave both reports intact.
function resultWarnings(report = "") {
  const warnings = [...new Set(report.match(/^Warning:.*$/gm))];
  const measured = new Set();
  const contact = /^Warning: (source|detector '?D[0-9]+'?) sampled area differs from geometric area by (.+)$/i;
  for (const warning of warnings) {
    const match = warning.match(contact);
    if (match && /^\d/.test(match[2])) measured.add(match[1].toLowerCase().replaceAll("'", ""));
  }
  return warnings.filter((warning) => {
    const match = warning.match(contact);
    return !match || !match[2].startsWith("more than") || !measured.has(match[1].toLowerCase().replaceAll("'", ""));
  });
}
function statusLine() {
  const { model, plots, result } = current;
  const stats = plots.stats;
  const metrics = [model.solver, model.meshType];
  if (stats) metrics.push(stats.nodes.toLocaleString() + " nodes", stats.elements.toLocaleString() + " tetrahedra");
  if (result?.solveSeconds != null) metrics.push(result.solveSeconds.toFixed(3) + " s");
  if (result?.linearResidual != null) metrics.push("Linear residual " + result.linearResidual.toExponential(2));
  if (result?.energy?.incoming_power > 0)
    metrics.push(
      "Energy error " +
        ((100 * Math.abs(result.energy.residual_power)) / result.energy.incoming_power).toPrecision(3) +
        "%",
    );
  const count = resultWarnings(result?.report).length;
  if (count) metrics.push("⚠ " + count + (count === 1 ? " warning" : " warnings"));
  $("diagnostics").textContent = metrics.join("    ·    ");
  $("diagnostics").disabled = !result;
  $("previous").hidden = !current.previous || !!result?.grid;
}
$("closeReport").onclick = () => $("reportDialog").close();
$("diagnostics").onclick = () => {
  $("reportTitle").textContent = "Solver diagnostics";
  $("reportBody").textContent = current.result.report;
  $("downloadCode").hidden = true;
  $("reportDialog").showModal();
};
$("python").onclick = () => {
  const model = current.model;
  const code = `"""Reproduce this contact experiment with MomentRT."""
from __future__ import annotations
import MomentRT
from MomentRT.models.skin import ShimojoThreeLayer850nm

# Positions, radii and mesh sizes in mm. Optical coefficients in inverse mm.
project = ${JSON.stringify(physicalModel(model), null, 4)}
units = MomentRT.ureg
width = project["width"]
origin = (-width / 2, -width / 2, 0) * units.mm
size = (width, width, project["depth"]) * units.mm
${
  model.sample === "Skin"
    ? "sample = ShimojoThreeLayer850nm(origin=origin, size=size)"
    : `sample = MomentRT.StructuredMedium(origin=origin, size=size)
for region in ${model.sample === "Uniform" ? '["base"]' : '["base", "layer"]'}:
    material = MomentRT.Material(
        phase_function=MomentRT.HenyeyGreenstein(),
        absorption=project[region + "Absorption"] / units.mm,
        reduced_scattering=project[region + "Scattering"] / units.mm,
        anisotropy=project["anisotropy"],
        refractive_index=project["index"],
    )
    if region == "base":
        sample.add_background(material=material)
    else:
        sample.add_layer(name="Upper layer", thickness=project["thickness"] * units.mm, material=material)`
}
for index, sphere in enumerate(project["spheres"], start=1):
    sample.add_structures(
        MomentRT.Sphere(
            name=f"Inclusion {index}",
            center=(sphere["x"], sphere["y"], sphere["z"]) * units.mm,
            radius=sphere["radius"] * units.mm,
            material=MomentRT.Material(
                phase_function=MomentRT.HenyeyGreenstein(),
                absorption=sphere["absorption"] / units.mm,
                reduced_scattering=sphere["scattering"] / units.mm,
                anisotropy=project["anisotropy"],
                refractive_index=${model.sample === "Skin" ? "1.4" : 'project["index"]'},
            ),
        ),
    )

sources = [
    MomentRT.SurfaceSource.on_face(
        sample=sample,
        face="z_min",
        coordinates={"x": disk["x"] * units.mm, "y": disk["y"] * units.mm},
        radius=disk["radius"] * units.mm,
        wavelength=project["wavelength"] * units.nm,
        optical_power=disk["power"] * units.mW,
        name=f"Source {index}",
    )
    for index, disk in enumerate(project["sources"], start=1)
]
detectors = {
    f"D{index}": MomentRT.SurfaceDetector.full_hemisphere_on_face(
        sample=sample,
        face="z_min",
        coordinates={"x": disk["x"] * units.mm, "y": disk["y"] * units.mm},
        radius=disk["radius"] * units.mm,
        name=f"Detector {index}",
    )
    for index, disk in enumerate(project["detectors"], start=1)
}
mesh = MomentRT.${model.meshType === "Cartesian" ? "Cartesian" : "Tetrahedral"}Mesh.from_sample(
    sample=sample,
    resolution=project["step"] * units.mm,
)
${
  model.meshType === "Tetrahedral" && model.refine !== "None"
    ? `mesh.refine_near(
    objects=${model.refine === "Both" ? "[*sources, *detectors.values()]" : model.refine === "Sources" ? "sources" : "list(detectors.values())"},
    resolution=project["contactStep"] * units.mm,
    distance=project["contactDistance"] * units.mm,
)`
    : ""
}
boundaries = MomentRT.Boundaries.uniform(
    condition=MomentRT.RobinBoundary(effective_reflectance=project["reflectance"]),
)
simulation = MomentRT.Simulation(
    medium=sample,
    mesh=mesh,
    source=sources[0] if len(sources) == 1 else MomentRT.SurfaceSourceGroup(sources=sources),
    detectors=detectors,
    solver=MomentRT.${choices.solver.includes(model.solver) ? model.solver : "P1"}(boundaries=boundaries${model.solver === "P1" ? ", retain_adjoint=True" : ""}),
)
report = simulation.validate()
if not report.valid:
    raise ValueError(report.summary())
result = simulation.run()
print(result.summary())
for name, detector in result.detectors.items():
    coupling = detector.collected_power / result.energy_balance["incoming_power"]
    print(f"{name} coupling = {coupling.to('').magnitude:.6%}")
${
  model.solver === "P1"
    ? `sensitivity = result.sensitivity(detector="${current.result?.detector ?? "D1"}")
adjoint = sensitivity.adjoint
`
    : ""
}`;
  $("reportTitle").textContent = "Python · " + model.name;
  $("reportBody").textContent = code;
  $("downloadCode").hidden = false;
  $("downloadCode").onclick = () => download("experiment.py", code, "text/x-python");
  $("reportDialog").showModal();
};

// The display grid spans the full sample, with z varying fastest.
function sampleGrid(grid, x, y, z) {
  const [nx, ny, nz] = grid.shape;
  const indices = [x * (nx - 1), y * (ny - 1), z * (nz - 1)];
  if (indices.some((v, i) => !Number.isFinite(v) || v < -1e-8 || v > grid.shape[i] - 1 + 1e-8)) return null;
  const [i, j, k] = indices.map((v, a) => Math.max(0, Math.min(grid.shape[a] - 2, Math.floor(v))));
  const [u, v, w] = [indices[0] - i, indices[1] - j, indices[2] - k];
  let value = 0;
  for (let a = 0; a < 2; a++)
    for (let b = 0; b < 2; b++) {
      const offset = ((i + a) * ny + j + b) * nz + k;
      value += (a ? u : 1 - u) * (b ? v : 1 - v) * ((1 - w) * grid.values[offset] + w * grid.values[offset + 1]);
    }
  return value;
}
function chooseDetector(index) {
  if (!current.result?.grid) return;
  current.result.detector = "D" + (index + 1);
  if (["adjoint", "banana"].includes(current.view)) select("Results", 0, true, current.view);
  else {
    render();
    if (scene.peer?.tab) scene.peer.tab.result.detector = current.result.detector;
    scene.draw();
  }
}
const profileChart = document.createElement("div");
profileChart.id = "profile";
new ResizeObserver(() => {
  if (profileChart.data && profileChart.clientWidth && profileChart.clientHeight) Plotly.Plots.resize(profileChart);
}).observe(profileChart);
function plotAnalysis(box, key) {
  const tab = current,
    { model, result } = tab;
  const traces = [];
  let locate;
  const nav = box.querySelector(".analysisTools");
  let xTitle = "",
    yTitle = "",
    note = "";
  const detector = result.detector ?? "D1";

  const profile = profileChart;
  if (["Coupling", "Separation"].includes(key)) {
    const series = [tab];
    if (tab.comparison?.result?.grid) series.push(tab.comparison);
    for (const project of series) {
      const readings = project.result.readings;
      const source = project.model.sources[tab.sourceIndex ?? 0] ?? project.model.sources[0];
      const names = Object.keys(readings);
      traces.push({
        name: project.model.name,
        type: key === "Coupling" ? "bar" : "scatter",
        mode: "markers+text",
        text: names,
        textposition: key === "Coupling" ? "none" : "top center",
        x: key === "Coupling" ? names : project.model.detectors.map((d) => Math.hypot(d.x - source.x, d.y - source.y)),
        y: names.map((n) => (100 * readings[n]) / project.result.energy.incoming_power),
        marker: {
          size: 11,
          color: project !== tab ? "#af9bf9" : names.map((n) => (n === detector ? "#4ae4c8" : "#388deb")),
        },
      });
    }
    if (key === "Separation") {
      const sources = document.createElement("select");
      sources.setAttribute("aria-label", "Distance from source");
      model.sources.forEach((s, i) => sources.add(new Option("Distance from S" + (i + 1), i)));
      sources.value = tab.sourceIndex ?? 0;
      sources.onchange = () => {
        tab.sourceIndex = +sources.value;
        dashboard();
      };
      nav.append(sources);
      note = "All sources active · distances use the selected source center.";
      xTitle = "Separation (mm)";
    }
    yTitle = "Coupling (%)";
  } else {
    const grid = analysisGrid(tab);
    if (!grid) return;
    const { width, depth } = model;
    yTitle = (grid.effect ? "Δ " : "") + (grid.unit ?? "W/m²");
    const coordinates = (tab.line ??= [-width / 2, 0, depth / 4, width / 2, 0, depth / 4]);
    const controls = document.createElement("div");
    controls.className = "profileControls";
    if (key === "Line" || key === "Radial") {
      for (const [i, name] of ["X₁", "Y₁", "Z₁", "X₂", "Y₂", "Z₂"].entries()) {
        if (key === "Radial" && i > 2) break;
        const label = document.createElement("label");
        label.textContent = name;
        const input = document.createElement("input");
        input.type = "number";
        input.step = "any";
        input.value = coordinates[i];
        input.onchange = () => {
          if (Number.isFinite(input.valueAsNumber)) coordinates[i] = input.valueAsNumber;
          dashboard();
        };
        label.append(input);
        controls.append(label);
      }
      if (key === "Line" && scene.field && !$("stage").hidden)
        button(
          controls,
          tab.drawLine ? "Cancel line" : "Draw line",
          () => {
            tab.drawLine = !tab.drawLine;
            tab.lineStart = null;
            dashboard();
            scene.draw();
          },
          tab.drawLine,
        );
      nav.prepend(controls);
    }
    const [x, y, z, endX, endY, endZ] = coordinates;
    const radius = width / 2 - Math.max(Math.abs(x), Math.abs(y));
    const length =
      key === "Line" ? Math.hypot(endX - x, endY - y, endZ - z) : key === "Radial" ? Math.max(0, radius) : depth;
    const distances = Array.from({ length: 101 }, (_, i) => (length * i) / 100);
    const locations = key === "Depth" ? model.sources : [{ x, y }];
    locate = (i, f) =>
      key === "Depth"
        ? [locations[i].x, locations[i].y, f * depth]
        : key === "Line"
          ? [x + f * (endX - x), y + f * (endY - y), z + f * (endZ - z)]
          : [x + radius * f, y, z];
    for (const [index, point] of locations.entries()) {
      const values = distances.map((d, i) => {
        if (key === "Radial") {
          let sum = 0;
          for (let a = 0; a < 64; a++) {
            const angle = (a * Math.PI) / 32;
            const val = sampleGrid(
              grid,
              0.5 + (x + d * Math.cos(angle)) / width,
              0.5 + (y + d * Math.sin(angle)) / width,
              z / depth,
            );
            if (val === null) return null;
            sum += val;
          }
          return sum / 64;
        }
        const f = i / 100;
        return key === "Line"
          ? sampleGrid(
              grid,
              0.5 + (x + f * (endX - x)) / width,
              0.5 + (y + f * (endY - y)) / width,
              (z + f * (endZ - z)) / depth,
            )
          : sampleGrid(grid, 0.5 + point.x / width, 0.5 + point.y / width, f);
      });
      if (key === "Depth" && grid === result.grid) {
        const [nx, ny, nz] = grid.shape;
        const offset =
          (Math.round((point.x / width + 0.5) * (nx - 1)) * ny + Math.round((point.y / width + 0.5) * (ny - 1))) * nz;
        const profile = result.profiles?.[index] ?? grid.values.slice(offset, offset + nz);
        traces.push({
          name: "S" + (index + 1),
          x: profile.map((v, i) => (depth * i) / (profile.length - 1)),
          y: profile,
          mode: "lines+markers",
        });
      } else traces.push({ name: key === "Depth" ? "S" + (index + 1) : key, x: distances, y: values, mode: "lines" });
      if (tab.comparison && tab.compareMode === "Split" && scene.peer?.field && key !== "Radial") {
        const reference = scene.peer.field;
        traces.push({
          name: tab.comparison.model.name + " · " + (index + 1),
          x: distances,
          y: distances.map((d, i) => {
            const [a, b, c] = locate(index, i / 100);
            return sampleGrid(reference, a / width + 0.5, b / width + 0.5, c / depth);
          }),
          mode: "lines",
          line: { dash: "dot" },
        });
      }
    }
    xTitle = (key === "Line" ? "Distance" : key === "Radial" ? "Radius" : "Depth") + " (mm)";
    note =
      "Display-grid interpolation · coordinates in mm" +
      (key === "Radial" ? " · mean over 64 angles at fixed depth" : "");
  }
  if (key === "Depth" && tab.view === "solve" && !result.effect && !tab.comparison)
    note = result.profiles
      ? "FEM interpolation below each source center"
      : "Nearest display-grid column below each source";
  const nonpositive = traces.some((t) => t.y.some((v) => v != null && v <= 0));
  const log = !nonpositive && !!tab.logCharts;
  const axis = button(
    nav,
    "Log Y",
    () => {
      tab.logCharts = !log;
      dashboard();
    },
    log,
  );
  axis.disabled = nonpositive;
  if (nonpositive) axis.title = "Log requires positive values";
  button(
    nav,
    "Normalize",
    () => {
      tab.normalized = !tab.normalized;
      dashboard();
    },
    tab.normalized,
  );
  if (tab.normalized) {
    for (const trace of traces) {
      const peak = Math.max(...trace.y.map((v) => Math.abs(v)));
      if (peak) trace.y = trace.y.map((v) => (v === null ? null : v / peak));
    }
    yTitle = "Fraction of peak magnitude";
  }
  button(nav, "PNG", () => exportPlot(profile, "png")).className = "exportStart";
  button(nav, "SVG", () => exportPlot(profile, "svg"));
  box.append(profile);
  const color = getComputedStyle(document.documentElement).getPropertyValue("--ink");
  Plotly.react(
    profile,
    traces,
    {
      margin: { l: 78, r: 16, b: 42, t: 20 },
      paper_bgcolor: "transparent",
      plot_bgcolor: "transparent",
      font: { size: 11, color },
      xaxis: {
        title: { text: xTitle },
        gridcolor: getComputedStyle(document.documentElement).getPropertyValue("--line"),
      },
      hovermode: "x unified",
      yaxis: {
        type: log ? "log" : "linear",
        title: { text: yTitle },
        gridcolor: getComputedStyle(document.documentElement).getPropertyValue("--line"),
      },
    },
    { responsive: true, displayModeBar: false },
  );
  if (locate)
    linkCursor(profile, (p) =>
      locate(
        tab.compareMode === "Split" && tab.comparison ? Math.floor(p.curveNumber / 2) : p.curveNumber,
        p.pointNumber / (p.data.x.length - 1),
      ),
    );
  if (["Coupling", "Separation"].includes(key))
    profile.on("plotly_click", (e) => {
      const p = e.points[0];
      if (p.curveNumber === 0) chooseDetector(p.pointNumber);
    });
  if (note) {
    const small = document.createElement("small");
    small.textContent = note;
    box.append(small);
  }
}
$("splitter").onpointerdown = (e) => $("splitter").setPointerCapture(e.pointerId);
$("splitter").onpointermove = (e) => {
  if (!$("splitter").hasPointerCapture(e.pointerId)) return;
  current.collapsed = false;
  const height = Math.max(
    current.panel === "Energy" ? 128 : 220,
    Math.min($("viewport").clientHeight * 0.62, $("viewport").getBoundingClientRect().bottom - e.clientY),
  );
  (current.panelHeights ??= {})[current.panel] = height;
  $("dashboard").style.height = height + "px";
  if ($("profile")?.data) Plotly.Plots.resize($("profile"));
};
function geometryTools(fields, type, index) {
  const tab = current,
    m = tab.model,
    list = m[type],
    active = list[index];
  const section = document.createElement("details");
  section.open = !!tab.arranging;
  section.ontoggle = () => (tab.arranging = section.open);
  section.innerHTML =
    '<summary>Arrange & align</summary><div class="tools"></div><label>Snap<select><option>Off</option><option>Axes & contacts</option><option>Grid</option></select></label>';
  const snap = section.querySelector("select");
  snap.value = tab.snap ?? "Off";
  snap.onchange = () => (tab.snap = snap.value);
  const picked = tab.selectedType === type ? tab.selected : new Set();
  tab.selectedType = type;
  tab.selected = picked;
  picked.add(index);
  const tools = section.querySelector(".tools");
  list.forEach((item, i) =>
    button(
      tools,
      type[0].toUpperCase().replace("S", type === "spheres" ? "I" : "S") + (i + 1),
      () => {
        if (picked.has(i) && i !== index) picked.delete(i);
        else picked.add(i);
        render();
        scene.draw();
      },
      picked.has(i),
    ),
  );
  const actions = document.createElement("div");
  actions.className = "tools";
  section.append(actions);
  for (const axis of ["x", "y"]) {
    button(actions, "Mirror " + axis.toUpperCase(), () => {
      remember();
      for (const i of picked) list[i][axis] *= -1;
      edited();
    });
    button(actions, "Space " + axis.toUpperCase(), () => {
      const objects = [...picked].map((i) => list[i]).sort((a, b) => a[axis] - b[axis]);
      const start = objects[0][axis],
        distance = objects.at(-1)[axis] - start;
      remember();
      objects.forEach((obj, i) => (obj[axis] = start + (i * distance) / (objects.length - 1)));
      edited();
    }).disabled = picked.size < 3;
  }
  if (type === "detectors") {
    section.insertAdjacentHTML(
      "beforeend",
      '<label>Pattern<select id="pattern"><option>Circle</option><option>Rectangle</option></select></label><label>Count<input id="count" type="number" value="4" min="2" max="16"></label><label>Radius / pitch (mm)<input type="number" id="pitch" step=".1" value="1.8"></label><p>Replace the selected detector with an array centered at x = y = 0.</p>',
    );
    button(section, "Create array", () => {
      const n = +$("count").value,
        p = +$("pitch").value,
        c = Math.ceil(Math.sqrt(n)),
        r = Math.ceil(n / c);
      if (!(p > 0 && Number.isInteger(n) && n >= 2 && n + list.length <= 17))
        return notify("Use a positive spacing and at most 16 detectors.");
      const items = Array.from({ length: n }, (_, i) => {
        const angle = (i * 2 * Math.PI) / n;
        const [x, y] =
          $("pattern").value === "Circle"
            ? [p * Math.cos(angle), p * Math.sin(angle)]
            : [p * ((i % c) - (c - 1) / 2), p * (Math.floor(i / c) - (r - 1) / 2)];
        return { ...active, x: +x.toFixed(6), y: +y.toFixed(6) };
      });
      if (items.some((d) => Math.max(Math.abs(d.x), Math.abs(d.y)) + d.radius > m.width / 2))
        return notify("Reduce the pitch or radius to fit the sample.");
      remember();
      list.splice(index, 1, ...items);
      picked.clear();
      edited();
    });
  }
  for (const element of section.querySelectorAll("button,input,select")) if (tab.busy) element.disabled = true;
  fields.append(section);
  fields.insertAdjacentHTML(
    "beforeend",
    "<h5>Appearance</h5><label>Color<input type='color' id='objectColor'></label>",
  );
  const color = $("objectColor");
  color.value = objectColor(type, active);
  color.disabled = !!tab.busy;
  if (active.color)
    button(color.parentElement, "Reset", () => {
      remember();
      delete active.color;
      tab.dirty = true;
      render();
      scene.draw();
    }).disabled = !!tab.busy;
  color.onchange = () => {
    remember();
    active.color = color.value;
    tab.dirty = true;
    render();
    scene.draw();
  };
  const label = document.createElement("label");
  label.innerHTML = 'Opacity<input type="range" min="0" max="100">';
  const range = label.lastChild;
  range.value = (active.opacity ?? 1) * 100;
  range.disabled = !!tab.busy;
  let changed = false;
  range.onchange = () => {
    changed = false;
    render();
  };
  range.oninput = () => {
    if (!changed) {
      remember();
      changed = true;
    }
    active.opacity = range.value / 100;
    tab.dirty = true;
    scene.draw();
  };
  fields.append(label);
}
function comparisonTools(menu) {
  const tab = current;
  const candidates = tabs.filter(
    (t) =>
      t !== tab &&
      t.result?.grid &&
      t.model.width === tab.model.width &&
      t.model.depth === tab.model.depth &&
      (!["banana", "adjoint"].includes(tab.view) || t.model.solver === "P1"),
  );
  if (!candidates.includes(tab.comparison)) tab.comparison = null;
  if (!candidates.length) return;
  const compare = document.createElement("label");
  compare.innerHTML = 'Compare<select id="compare" aria-label="Compare"><option value="">Off</option></select>';
  const select = compare.lastChild;

  candidates.forEach((t, i) =>
    select.add(new Option(t.model.name + " · " + t.model.solver, i, false, t === tab.comparison)),
  );
  select.onchange = () => {
    tab.comparison = select.value === "" ? null : candidates[+select.value];
    tab.compareMode = "Split";
    tab.result.effect = false;
    render();
    $("compare")?.focus({ preventScroll: true });
    display(tab.view);
  };
  menu.append(compare);

  if (tab.comparison) {
    const label = document.createElement("label");
    label.innerHTML =
      "Display<select id='compareMode' aria-label='Comparison display'><option>Split</option><option>Difference</option><option>Relative</option></select>";
    label.lastChild.value = tab.compareMode;
    label.lastChild.onchange = () => {
      tab.compareMode = label.lastChild.value;
      render();
      $("compareMode")?.focus({ preventScroll: true });
      display(tab.view);
    };
    menu.append(label);
  }
}
Object.assign(infoDescriptions, {
  python: "Show and download an editable Python script that rebuilds this experiment with the MomentRT API.",
  diagnostics:
    "Open the full solver report. Energy balance and linear residuals alone cannot establish mesh convergence.",
  cube: "Click a face for a straight-on view or an edge for an angled view. Click the surrounding space to reset.",
  legend: "Drag the upper or lower half of the vertical scale to change its limits. Double-click to reset.",
  splitter: "Drag up or down to change the height of the result charts.",
  "Arrange & align": "Shift-click objects of the same kind or select their IDs here to mirror or evenly space them.",
  Snap: "Align positions with the center axes, other contacts or multiples of the global mesh size.",
  "Object opacity": "Set how transparent this object looks. The optical model stays unchanged.",
  pattern: "Place detector centers around a circle or in rows and columns.",
  pitch: "Set the circle radius or the distance between neighboring grid positions in millimeters.",
  count: "Choose how many detectors to create. A project can contain up to 16.",
  "Create array":
    "Replace the active detector with a centered array of matching apertures. Other detectors stay in place.",
  "Mesh overlay": "Draw the preview edges over the current field. The mesh preview can omit edges on fine meshes.",
  isoValue:
    "Enter a threshold in the physical units of the displayed field. Leave blank for the midpoint of the color scale.",
  compare: "Choose another solved project with the same sample dimensions. Both views use a shared scale.",
  compareMode:
    "Compare side by side or subtract the reference. Relative change divides that difference by the reference.",
  palette: "Change the color ramp. Signed differences use a fixed diverging ramp centered at zero.",
  flowMode:
    "Follow estimated streamlines through nearby sampled flux vectors, or inspect individual vectors with arrows.",
  Coupling: "Compare detector power as a percentage of total injected power. Select a bar to highlight that aperture.",
  Separation: "Plot coupling against distance from a source. Other sources remain active.",
  Line: "Enter the two endpoints in millimeters to sample the displayed field along a straight line.",
  Radial: "Choose a center and depth in millimeters. The profile averages 64 directions at each radius.",
  spacing: "Use a list or generate evenly spaced values in linear or logarithmic coordinates.",
  spacingB: "Choose how to space the values on the vertical axis of the map.",
  secondKey: "Add a second parameter. Studio solves every pair and maps one detector at a time.",
  seriesB: "Use a comma-separated list or enter start, end and number of samples for generated values.",
  mapDetector: "Select a detector to show its response over both study parameters.",
  pauseStudy: "Pause after the current solve finishes, or continue the remaining runs.",
  saveSweep: "Save the project settings, study values, detector readings and diagnostics together as JSON.",
  loadSweep: "Reopen a saved study and its detector results in a new project.",
  "View 3D": "Recompute this row in a new project with the 3D volume display.",
});

function geometryPanel(menu, tab) {
  const panel = document.createElement("section");
  panel.className = "geometryPanel";
  panel.innerHTML = "<h3>Layers &amp; objects<span></span></h3>";
  const split =
    tab.compareMode === "Split" &&
    tab.comparison?.result?.grid &&
    tab.view !== "flux" &&
    (tab.view !== "solve" || tab.model.view === "volume");
  const allChecks = [];
  for (const project of split ? [tab, tab.comparison] : [tab]) {
    const state = overlayState(project),
      m = project.model;
    const entries = sampleLayers(m).map(({ name, start, end, id, color }) => ({
      id,
      name,
      color,
      detail: start + "–" + end + " mm",
    }));
    for (const type of ["spheres", "sources", "detectors"]) {
      m[type].forEach((item, i) =>
        entries.push({
          id: type + i,
          name: item.label || types[type] + " " + (i + 1),
          color: objectColor(type, item),
          detail: type === "spheres" ? "z " + item.z + " mm" : "Ø " + +(2 * item.radius).toPrecision(4) + " mm",
        }),
      );
    }
    if (
      (tab.view !== "solve" || tab.model.view === "volume") &&
      project.plots.mesh?.data.some((t) => t.name?.toLowerCase().includes("edge"))
    )
      entries.push({ id: "mesh", name: "Mesh overlay", color: "#65abdf", detail: "Edges" });
    const group = document.createElement("div");
    group.className = "geometryList";
    const redraw = () => {
      if (tab !== current) return;
      if (tab.panel === "Section") dashboard();
      if ($("plot").hidden) scene.draw();
      else display(tab.view);
    };
    const master = document.createElement("label");
    master.innerHTML = '<input type="checkbox" data-info="overlay"><strong></strong>';
    master.lastChild.textContent = split ? (project === tab ? "Active" : "Reference") + " · " + m.name : "All geometry";
    group.append(master);
    const opacity = document.createElement("label");
    opacity.className = "overlayOpacity";
    opacity.innerHTML =
      'Opacity<input type="range" min="5" max="100" step="5" aria-label="Object opacity" data-info="overlayOpacity"><output></output>';
    const range = opacity.querySelector("input");
    range.value = Math.round(state.opacity * 100);
    opacity.lastChild.value = range.value + "%";
    range.oninput = () => {
      state.opacity = range.valueAsNumber / 100;
      opacity.lastChild.value = range.value + "%";
      if ($("plot").hidden) scene.draw();
    };
    range.onchange = () => {
      if (!$("plot").hidden) display(tab.view);
    };
    group.append(opacity);
    const checks = [];
    const sync = () => {
      panel.querySelector("h3 span").textContent =
        allChecks.filter((check) => check.checked).length + " / " + allChecks.length;
      const count = checks.filter((check) => check.checked).length;
      master.firstChild.checked = count === entries.length;
      master.firstChild.indeterminate = count > 0 && count < entries.length;
    };
    for (const { id, name, color, detail } of entries) {
      const label = document.createElement("label");
      label.innerHTML = '<input type="checkbox" data-info="overlay"><i></i><span></span><small></small>';
      const check = label.firstChild;
      if (id === "mesh") check.dataset.info = "Mesh overlay";
      check.checked = !state.hidden.has(id);
      check.setAttribute("aria-label", name);
      label.querySelector("i").style.background = color;
      label.querySelector("span").textContent = name;
      label.lastChild.textContent = detail;
      check.onchange = () => {
        if (check.checked) state.hidden.delete(id);
        else state.hidden.add(id);
        sync();
        redraw();
      };
      checks.push(check);
      group.append(label);
    }
    master.firstChild.onchange = () => {
      checks.forEach((check, i) => {
        check.checked = master.firstChild.checked;
        const id = entries[i].id;
        if (check.checked) state.hidden.delete(id);
        else state.hidden.add(id);
      });
      sync();
      redraw();
    };
    allChecks.push(...checks);
    sync();
    panel.append(group);
  }
  menu.append(panel);
}
Object.assign(infoDescriptions, {
  overlayOpacity:
    "Adjust the transparency of visible geometry and mesh edges. Labels and the solved field stay unchanged.",
  overlay: "Toggle a geometry guide. The solved field, active materials and detector readings stay unchanged.",
});

// Keep the field traces and slider indices intact in Plotly's optional views.
function appendPlotGeometry(tab, data) {
  const m = tab.model,
    state = overlayState(tab);
  const a = m.width / 2;
  for (const trace of data) {
    if (!trace.legendgroup?.startsWith("momentrt-overlay-")) continue;
    const index = Number(trace.legendgroup.split("-").at(-1));
    const key = index < m.sources.length ? "sources" + index : "detectors" + (index - m.sources.length);
    trace.visible = !state.hidden.has(key);
    trace.opacity = state.opacity;
  }
  for (const layer of sampleLayers(m)) {
    if (state.hidden.has(layer.id)) continue;
    const x = [-a, a, a, -a, -a, a, a, -a],
      y = [-a, -a, a, a, -a, -a, a, a],
      z = [layer.start, layer.start, layer.start, layer.start, layer.end, layer.end, layer.end, layer.end];
    const path = [0, 1, 2, 3, 0, 4, 5, 6, 7, 4, null, 1, 5, null, 2, 6, null, 3, 7];
    const coords = [x, y, z].map((axis) => path.map((i) => (i === null ? null : axis[i])));
    data.push({
      type: "scatter3d",
      mode: "lines",
      x: coords[0],
      y: coords[1],
      z: coords[2],
      name: layer.name,
      showlegend: true,
      hoverinfo: "skip",
      opacity: state.opacity,
      line: { color: layer.color, width: 2 },
    });
  }
  m.spheres.forEach((sphere, i) => {
    if (state.hidden.has("spheres" + i)) return;
    const { x, y, z, radius } = sphere;
    const theta = Array.from({ length: 49 }, (_, k) => (k * Math.PI) / 24);
    const latitudes = theta.slice(0, 25);
    data.push({
      type: "surface",
      x: latitudes.map((t) => theta.map((u) => x + radius * Math.sin(t) * Math.cos(u))),
      y: latitudes.map((t) => theta.map((u) => y + radius * Math.sin(t) * Math.sin(u))),
      z: latitudes.map((t) => theta.map(() => z + radius * Math.cos(t))),
      colorscale: [
        [0, objectColor("spheres", sphere)],
        [1, objectColor("spheres", sphere)],
      ],
      opacity: state.opacity,
      name: sphere.label || "Inclusion " + (i + 1),
      showlegend: true,
      showscale: false,
      hoverinfo: "skip",
    });
  });
}
function contrastSummary(panel, tab, original, reference) {
  const { model, result, view } = tab;
  const fieldName = { solve: "Fluence", adjoint: "Adjoint", banana: "Absorption sensitivity" }[view];
  const unit = original.unit ?? "W/m²";
  panel.innerHTML =
    "<h5>Inclusion effect</h5><table><caption></caption><thead><tr><th>Center</th><th>Without</th><th>With</th><th>Change</th></tr></thead><tbody></tbody></table>";
  panel.querySelector("caption").textContent = fieldName + (unit === "dimensionless" ? "" : " (" + unit + ")");
  const body = panel.querySelector("tbody");
  for (const [index, sphere] of model.spheres.entries()) {
    const row = body.insertRow();
    const jump = button(row.insertCell(), "I" + (index + 1) + " ↗", () => {
      tab.axis = 1;
      tab.section = [0.5 + sphere.x / model.width, 0.5 + sphere.y / model.width, sphere.z / model.depth];
      tab.panel = "Section";
      tab.collapsed = false;
      tab.expanded = false;
      dashboard();
    });
    jump.title = "Section through " + (sphere.label || "inclusion " + (index + 1));
    jump.dataset.info = "centerSection";
    const coordinates = [0.5 + sphere.x / model.width, 0.5 + sphere.y / model.width, sphere.z / model.depth];
    const before = sampleGrid(reference, ...coordinates),
      after = sampleGrid(original, ...coordinates);
    for (const value of [before, after]) row.insertCell().textContent = value === null ? "—" : +value.toPrecision(4);
    showChange(row.insertCell(), before, after);
  }
  panel.insertAdjacentHTML("beforeend", "<small>Interpolated centers · All inclusions removed for reference</small>");
  if (result.baseline?.readings) {
    const table = $("fields").querySelector(".coupling table");
    const header = table.tHead.rows[0].cells[3];
    header.textContent = "Change";
    header.title = "Power change from the no-inclusion reference";
    for (const row of table.tBodies[0].rows) {
      const name = row.dataset.detector;
      showChange(row.cells[3], result.baseline.readings[name], result.readings[name]);
    }
  }
}
function showChange(cell, before, after) {
  if (before === null || after === null || before === 0) {
    cell.textContent = "—";
    return;
  }
  const change = (100 * (after - before)) / Math.abs(before);
  cell.textContent =
    (change > 0 ? "+" : "") +
    (change !== 0 && Math.abs(change) < 0.01 ? change.toExponential(1) : +change.toFixed(2)) +
    "%";
  cell.title =
    "Change relative to the magnitude without inclusions · " + before.toPrecision(6) + " → " + after.toPrecision(6);
  cell.className = change < 0 ? "decrease" : change > 0 ? "increase" : "";
}
function analysisGrid(tab) {
  if (tab.view === "flux") return tab.result.grid;
  if (tab.view === "solve" && tab.model.view !== "volume") return tab.result.grid;
  if (scene.tab === tab && scene.field && scene.fieldView === tab.view && !$("stage").hidden) return scene.field;
  return tab.view === "solve" ? tab.result.grid : null;
}
function linkCursor(chart, position) {
  chart.on("plotly_hover", (event) => {
    if (!scene.field) return;
    scene.marker = position(event.points[0]);
    scene.draw();
  });
  chart.on("plotly_unhover", () => {
    scene.marker = null;
    scene.draw();
  });
}
function sectionPanel(box, tab) {
  const grid = analysisGrid(tab);
  if (!grid) return;
  const { width, depth } = tab.model;
  const nav = box.querySelector(".analysisTools"),
    profile = profileChart;
  const axis = tab.axis ?? 2,
    other = [0, 1, 2].filter((i) => i !== axis);
  const [a, b] = other;
  const plane = document.createElement("select");
  plane.setAttribute("aria-label", "Section plane");
  plane.dataset.info = "Section plane";
  ["YZ", "XZ", "XY"].forEach((value, i) => plane.add(new Option(value, i)));
  plane.value = axis;
  plane.onchange = () => {
    tab.axis = +plane.value;
    dashboard();
  };
  const slider = document.createElement("input"),
    readout = document.createElement("output");
  slider.type = "range";
  slider.min = 0;
  slider.max = grid.shape[axis] - 1;
  slider.setAttribute("aria-label", "Section index");
  slider.dataset.info = "Section index";
  const indices = (tab.section ??= [0.5, 0.5, 0.5]);
  slider.value = Math.round(indices[axis] * slider.max);
  nav.append(plane, slider, readout);
  button(nav, "PNG", () => exportPlot(profile, "png")).className = "exportStart";
  button(nav, "SVG", () => exportPlot(profile, "svg"));
  box.append(profile);
  const axes = grid.shape.map((n, i) =>
    Array.from({ length: n }, (_, k) => (i === 2 ? (depth * k) / (n - 1) : width * (k / (n - 1) - 0.5))),
  );
  const names = ["X", "Y", "Z"];
  const coords = [0, 0, 0];
  const color = getComputedStyle(document.documentElement).getPropertyValue("--ink");
  slider.oninput = () => {
    indices[axis] = slider.valueAsNumber / +slider.max;
    coords[axis] = axes[axis][slider.valueAsNumber];
    readout.textContent = names[axis] + " " + +coords[axis].toFixed(3) + " mm";
    const z = axes[b].map((_, j) =>
      axes[a].map((_, i) => {
        const ijk = [];
        ijk[axis] = slider.valueAsNumber;
        ijk[a] = i;
        ijk[b] = j;
        return grid.values[(ijk[0] * grid.shape[1] + ijk[1]) * grid.shape[2] + ijk[2]];
      }),
    );
    if (scene.field && scene.tab === tab && !$("stage").hidden) {
      scene.draw();
    }
    const shapes = [];
    const hidden = overlayState(tab).hidden;
    tab.model.spheres.forEach((sphere, i) => {
      if (hidden.has("spheres" + i)) return;
      const center = [sphere.x, sphere.y, sphere.z];
      const square = sphere.radius ** 2 - (coords[axis] - center[axis]) ** 2;
      if (square <= 0) return;
      const radius = Math.sqrt(square);
      for (const [color, lineWidth] of [
        ["#0a1422", 3],
        ["#ffffff", 1.5],
      ])
        shapes.push({
          type: "circle",
          x0: center[a] - radius,
          x1: center[a] + radius,
          y0: center[b] - radius,
          y1: center[b] + radius,
          line: { color, width: lineWidth, dash: "dot" },
        });
    });
    const sectionUnit = (grid.effect ? "Δ " : "") + (grid.unit ?? "W/m²");
    Plotly.react(
      profile,
      [
        {
          type: "heatmap",
          x: axes[a],
          y: axes[b],
          z,
          colorscale: grid.signed
            ? [
                [0, "#2bcaff"],
                [0.25, "#2189c1"],
                [0.5, "#262838"],
                [0.75, "#ff821a"],
                [1, "#fffabf"],
              ]
            : "Viridis",
          zmid: grid.signed ? 0 : undefined,
          colorbar: { title: { text: sectionUnit }, thickness: 12 },
          hovertemplate:
            names[a] +
            " %{x:.3g} mm · " +
            names[b] +
            " %{y:.3g} mm<br>%{z:.5g} " +
            (grid.unit ?? "W/m²") +
            "<extra></extra>",
        },
      ],
      {
        shapes,
        margin: { l: 65, t: 8, b: 38, r: 70 },
        font: { color, size: 11 },
        paper_bgcolor: "transparent",
        plot_bgcolor: "transparent",
        xaxis: { title: { text: names[a] + " (mm)" }, constrain: "domain" },
        yaxis: {
          title: { text: names[b] + " (mm)" },
          autorange: b === 2 ? "reversed" : true,
          scaleanchor: "x",
          constrain: "domain",
        },
      },
      { responsive: true, displayModeBar: false },
    );
  };
  slider.oninput();
  linkCursor(profile, (p) => {
    coords[a] = p.x;
    coords[b] = p.y;
    return [...coords];
  });
}
function matrixPanel(box, tab) {
  const { result, model } = tab;
  const nav = box.querySelector(".analysisTools");
  const detectors = Object.keys(result.readings);
  if (model.sources.length === 1) result.matrix = [{ readings: result.readings, energy: result.energy }];
  if (!result.matrix) {
    const run = button(nav, result.measuring ? "Measuring…" : "Run matrix", async () => {
      result.measuring = true;
      run.disabled = true;
      const rows = [];
      try {
        for (let i = 0; i < model.sources.length; i++) {
          if (result !== tab.result || !tabs.includes(tab)) return;
          run.textContent = "Source " + (i + 1) + " / " + model.sources.length;
          const row = await evaluate({ model, activeSource: i }, "measure");
          if (!row.valid) throw Error(row.report);
          rows.push(row);
        }
        result.matrix = rows;
      } catch (error) {
        notify(error.message);
      } finally {
        result.measuring = false;
        if (current === tab) dashboard();
      }
    });
    run.disabled = !!result.measuring;
    box.insertAdjacentHTML(
      "beforeend",
      "<p>Run one measurement per source, keeping all contact refinement. Each column represents one detector.</p>",
    );
    return;
  }
  button(nav, tab.matrixPercent ? "Show µW" : "Show %", () => {
    tab.matrixPercent = !tab.matrixPercent;
    dashboard();
  });
  const table = document.createElement("table"),
    head = table.createTHead().insertRow(),
    body = table.createTBody();
  head.insertCell().textContent = tab.matrixPercent ? "Coupling (%)" : "Power (µW)";
  detectors.forEach((name, i) =>
    button(head.insertCell(), name, () => chooseDetector(i), (result.detector ?? "D1") === name),
  );
  const csv = ["source,detector,power_uW,coupling_percent"];
  const peak = Math.max(...result.matrix.flatMap((row) => Object.values(row.readings).map(Math.abs)));
  result.matrix.forEach((reading, i) => {
    const row = body.insertRow();
    row.insertCell().textContent = "S" + (i + 1);
    detectors.forEach((name, j) => {
      const cell = row.insertCell(),
        power = reading.readings[name],
        percent = (100 * power) / reading.energy.incoming_power;
      csv.push(["S" + (i + 1), name, power, percent].join(","));
      const control = button(cell, String(+(tab.matrixPercent ? percent : power).toPrecision(5)), () =>
        chooseDetector(j),
      );
      control.style.backgroundColor = "rgba(34,170,215," + (0.08 + (0.45 * Math.abs(power)) / (peak || 1)) + ")";
      control.title = power.toPrecision(5) + " µW · " + percent.toPrecision(4) + "% of S" + (i + 1);
    });
  });
  box.append(table);
  for (const [index, row] of result.matrix.entries()) {
    if (!row.report?.includes("Warning:")) continue;
    const details = document.createElement("details");
    details.innerHTML = "<summary>Source " + (index + 1) + " · sampling and solver diagnostics</summary><pre></pre>";
    details.lastChild.textContent = row.report;
    box.append(details);
  }
  button(nav, "Matrix CSV", () => download("matrix.csv", csv.join("\n"), "text/csv")).className = "exportStart";
}
