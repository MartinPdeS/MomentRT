"use strict";
const $ = (id) => document.getElementById(id);
const icons = {
  expand: "M4 10V4H10 M14 4H20V10 M20 14V20H14 M10 20H4V14",
  restore: "M10 4V10H4 M20 10H14V4 M14 20V14H20 M4 14H10V20",
  up: "M5 15L12 8L19 15",
  down: "M5 9L12 16L19 9",
  layers: "M12 3 2 8l10 5 10-5-10-5Zm-10 9 10 5 10-5M2 16l10 5 10-5",
  code: "M7 6L1 12L7 18M17 6L23 12L17 18M14 3L10 21",
  trash: "M4 6H20M9 6V3H15V6M6 6L7 21H17L18 6M10 10V17M14 10V17",
  copy: "M9 9H21V21H9ZM5 15H3V3H15V5",
  home: "M3 10L12 3 21 10V21H15V14H9V21H3Z",
  plus: "M12 4V20M4 12H20",
  folder: "M2 19V5H9L12 8H21V11M2 19L5 11H23L20 19Z",
  drive: "M2 13L5 5H19L22 13V19H2ZM2 13H22M6 16H7",
  save: "M3 3H17L21 7V21H3ZM7 3V9H16V3M7 21V14H17V21",
  clock: "M3 12A9 9 0 1 0 6 5L3 8M3 3V8H8M12 7V12L16 14",
  chart: "M3 3V21H21M6 15L11 10L15 13L21 5",
  book: "M4 4V20M9 4V20M14 4L20 20",
  check: "M3 12L9 18 21 5",
  play: "M6 3L21 12 6 21Z",
  box: "M3 7L12 2 21 7V17L12 22 3 17ZM3 7L12 12 21 7M12 12V22",
  sun: "M17 12A5 5 0 1 1 7 12A5 5 0 1 1 17 12M12 1V4M12 20V23M1 12H4M20 12H23M4 4L6 6M18 18L20 20M4 20L6 18M18 6L20 4",
  moon: "M20 15A9 9 0 0 1 9 3A9.5 9.5 0 1 0 20 15Z",
  grid: "M3 3H21V21H3ZM9 3V21M15 3V21M3 9H21M3 15H21",
  disk: "M21 12A9 9 0 1 1 3 12A9 9 0 1 1 21 12M15 12A3 3 0 1 1 9 12A3 3 0 1 1 15 12",
};
function icon(key) {
  return `<svg class="icon" aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="${icons[key]}"/></svg>`;
}
document.querySelectorAll("[data-i]").forEach((el) => el.insertAdjacentHTML("afterbegin", icon(el.dataset.i)));
function button(parent, label, click, active = false) {
  const el = document.createElement("button");
  el.textContent = label;
  el.onclick = click;
  if (active) el.setAttribute("aria-pressed", "true");
  parent.append(el);
  return el;
}
const base = {
  name: "Contact sensor",
  sample: "Uniform",
  solver: "P1",
  view: "volume",
  width: 6,
  depth: 4,
  step: 0.5,
  meshType: "Tetrahedral",
  refine: "Both",
  contactStep: 0.35,
  contactDistance: 0.3,
  displayStep: 0.25,
  baseAbsorption: 0.02,
  baseScattering: 1,
  layerAbsorption: 0.04,
  layerScattering: 1.5,
  index: 1.4,
  anisotropy: 0.8,
  thickness: 1,
  wavelength: 850,
  power: 1,
  sourceX: -1,
  sourceRadius: 0.8,
  detectorX: 1,
  detectorRadius: 0.8,
  reflectance: 0,
};
const examples = [
  ["Contact sensor", "Diffusion", "Measure diffuse return from a uniform phantom.", {}],
  [
    "Off-center absorber",
    "Asymmetry",
    "Compare D1 and D2 with an absorber beneath the right arm.",
    {
      sourceX: 0,
      contactStep: 0.165,
      sourceRadius: 0.56,
      detectors: [
        { x: -2, y: 0, radius: 0.56 },
        { x: 2, y: 0, radius: 0.56 },
      ],
      spheres: [{ x: 1, y: 0, z: 1, radius: 0.8, absorption: 0.6, scattering: 1 }],
    },
  ],
  [
    "Deep banana",
    "Sensitivity",
    "Run, then choose Absorption sensitivity and Front to see the sensitivity at 5 mm separation.",
    {
      width: 8,
      depth: 5,
      sourceX: -2.5,
      detectorX: 2.5,
      sourceRadius: 0.56,
      detectorRadius: 0.56,
      contactStep: 0.165,
    },
  ],
  [
    "Symmetric control",
    "Asymmetry",
    "Compare the same detector pair without the absorber.",
    {
      sourceX: 0,
      contactStep: 0.165,
      sourceRadius: 0.56,
      detectors: [
        { x: -2, y: 0, radius: 0.56 },
        { x: 2, y: 0, radius: 0.56 },
      ],
    },
  ],
  [
    "Unequal beams",
    "Asymmetry",
    "Two offset sources share 1 mW in a 4 to 1 ratio.",
    {
      sources: [
        { x: -1.6, y: -1.2, radius: 0.65, power: 0.8 },
        { x: -1, y: 1.4, radius: 0.45, power: 0.2 },
      ],
      detectorX: 1.6,
    },
  ],
  [
    "Diagonal probe",
    "Asymmetry",
    "Follow the field across both lateral axes in a layered phantom.",
    {
      sample: "Layered",
      sources: [{ x: -1.5, y: 1.5, radius: 0.65, power: 1 }],
      detectors: [{ x: 1.4, y: -1, radius: 0.75 }],
    },
  ],
  [
    "Near and far",
    "Sensitivity",
    "Switch the adjoint between detectors 1.5 and 4 mm from S1.",
    {
      sourceX: -2,
      sourceRadius: 0.55,
      detectors: [
        { x: -0.5, y: 0, radius: 0.5 },
        { x: 2, y: 0, radius: 0.5 },
      ],
    },
  ],
  [
    "Buried target",
    "Sensitivity",
    "Locate a centered absorber within the sensitivity volume.",
    { sourceX: -2, detectorX: 2, spheres: [{ x: 0, y: 0, z: 1.5, radius: 0.7, absorption: 0.35, scattering: 1 }] },
  ],
  [
    "Scattering pocket",
    "Asymmetry",
    "Examine flux around a low-scattering inclusion.",
    {
      sourceX: -1.7,
      detectorX: 1.7,
      spheres: [{ x: -0.5, y: 0.65, z: 1.3, radius: 1, absorption: 0.02, scattering: 0.25 }],
    },
  ],
  [
    "Four directions",
    "Arrays",
    "Compare four equal apertures around a central source.",
    {
      sourceX: 0,
      detectors: [
        [2, 0],
        [0, 2],
        [-2, 0],
        [0, -2],
      ].map(([x, y]) => ({ x, y, radius: 0.55 })),
    },
  ],
  [
    "Twin illumination",
    "Arrays",
    "See both sources contribute to a single detector response.",
    {
      sources: [
        { x: 0, y: -1.8, power: 0.5, radius: 0.6 },
        { x: 0, y: 1.8, power: 0.5, radius: 0.6 },
      ],
      detectorX: 0,
    },
  ],
  [
    "Skin probe array",
    "Skin",
    "Sample skin at three distances along one row.",
    {
      sample: "Skin",
      sourceX: -2,
      sourceRadius: 0.5,
      detectors: [-0.7, 0.6, 1.9].map((x) => ({ x, y: 0, radius: 0.45 })),
    },
  ],
  [
    "Absorbing cap",
    "Sensitivity",
    "Inspect sensitivity across a 0.75 mm absorbing layer.",
    { sample: "Layered", thickness: 0.75, layerAbsorption: 0.18, sourceX: -1.8, detectorX: 1.8 },
  ],
  [
    "Aperture contrast",
    "Arrays",
    "Compare unequal apertures at equal center distances.",
    {
      sourceX: 0,
      detectors: [
        { x: -1.85, y: 0, radius: 0.4 },
        { x: 1.85, y: 0, radius: 1 },
      ],
    },
  ],
  [
    "Reflective boundary",
    "Diffusion",
    "Compare the contact sensor with 70% effective reflectance.",
    { reflectance: 0.7 },
  ],
  [
    "Two-layer phantom",
    "Diffusion",
    "Inspect a more strongly scattering surface layer.",
    { sample: "Layered", sourceX: 0, detectorX: 1.9 },
  ],
  [
    "Skin at 850 nm",
    "Skin",
    "Explore the Shimojo three-layer sample.",
    { sample: "Skin", sourceX: -1.6, detectorX: 1.6 },
  ],
  [
    "Wide illumination",
    "Diffusion",
    "Compare a larger spot with a small aperture.",
    { sourceRadius: 1.45, detectorRadius: 0.5, detectorX: 1.5, reflectance: 0.5, view: "isosurfaces" },
  ],
  [
    "Layered SP3",
    "Higher moments",
    "Solve simplified third-order transport across two layers.",
    { sample: "Layered", solver: "SP3", thickness: 2, sourceX: 1, detectorX: -1 },
  ],
  [
    "Full P3",
    "Higher moments",
    "Solve coupled even-parity fields for a narrow spot.",
    { solver: "P3", sourceRadius: 0.55, sourceX: -0.5, detectorX: 1.4 },
  ],
];
function gallery(category) {
  $("filters").replaceChildren();
  $("gallery").replaceChildren();
  for (const group of ["All", ...new Set(examples.map((example) => example[1]))])
    button($("filters"), group, () => gallery(group), category === group);
  examples.forEach(([name, group, hint, settings], i) => {
    if (category !== "All" && group !== category) return;
    const model = normalize({ ...base, ...settings, name });
    const card = button($("gallery"), "", () => openProject(model));
    card.className = "model";
    const tone = {
      Diffusion: "#528fff",
      Asymmetry: "#fa6579",
      Sensitivity: "#ff9654",
      Arrays: "#45c6b8",
      Skin: "#e487bc",
      "Higher moments": "#9d89ff",
    }[group];
    card.style.setProperty("--category", tone);
    const layers =
      model.sample === "Skin"
        ? [8, 19, 18]
        : model.sample === "Layered"
          ? [model.thickness * 11, 45 - model.thickness * 11]
          : [45];
    let offset = 0;
    card.innerHTML = `<svg viewBox="0 0 300 150" aria-hidden="true">
 <defs><pattern id="grid${i}" width="40" height="16" patternUnits="userSpaceOnUse"><path d="M0 8L20 0 40 8 20 16Z" stroke="#29394e" fill="none" stroke-width=".6"/></pattern>
 <linearGradient id="top${i}" x2="1" y2="1"><stop stop-color="${tone}" stop-opacity=".85"/><stop offset="1" stop-color="${tone}" stop-opacity=".28"/></linearGradient></defs>
 <rect width="300" height="150" fill="url(#grid${i})"/>
 ${layers
   .map((h, j) => {
     const y = offset;
     offset += h;
     return `<g transform="translate(0 ${y})" stroke="${tone}" stroke-width=".7" fill="${j === 1 ? "#e1ba8c" : tone}"><path d="M40 54L153 96v${h}L40 ${54 + h}Z" fill-opacity="${0.38 - j * 0.08}"/><path d="M153 96L260 54v${h}L153 ${96 + h}Z" fill-opacity="${0.19 + j * 0.11}"/></g>`;
   })
   .join("")}
 <path d="M40 54L147 12 260 54 153 96Z" stroke="${tone}" fill="url(#top${i})"/>
 ${model.spheres.map(({ x, y, z, radius }) => `<circle cx="${150 + (110 * (x - y)) / model.width}" cy="${54 + (42 * (x + y)) / model.width + (45 * z) / model.depth}" r="${(radius * 155) / model.width}" fill="#ea759e" fill-opacity=".72" stroke="#ffbad0"/>`).join("")}
 ${[model.sources, model.detectors]
   .flatMap((items, j) =>
     items.map(({ x, y, radius, power }) => {
       const r = (radius * 155) / model.width,
         color = j ? "#7af3dc" : "#ffb35a";
       return `<g transform="translate(${150 + (110 * (x - y)) / model.width} ${54 + (42 * (x + y)) / model.width})" opacity="${j ? 1 : 0.45 + (0.55 * power) / Math.max(...items.map((item) => item.power))}" stroke="${color}" fill="${color}"><ellipse rx="${r}" ry="${r * 0.38}" fill-opacity=".72" stroke-width="1.6"/><ellipse rx="${r + 5}" ry="${r * 0.38 + 3}" fill="none"/><path d="${j ? "M0 -5V-35m-5 5 5-5 5 5" : "M0 -35V-5m-5-5 5 5 5-5"}" stroke-width="2" fill="none"/></g>`;
     }),
   )
   .join("")}</svg>
 <small>${group}</small><strong class="spread">${name}<span>↗</span></strong><span>${hint}</span>`;
  });
}
gallery("All");
const groups = {
  Sample: [
    "box",
    [
      "name",
      "sample",
      "width",
      "depth",
      "baseAbsorption",
      "baseScattering",
      "index",
      "anisotropy",
      "thickness",
      "layerAbsorption",
      "layerScattering",
    ],
    "Square footprint centered at x = y = 0. Depth increases along +z. Custom coefficients are monochromatic with a Henyey–Greenstein phase function.",
  ],
  Source: [
    "sun",
    [],
    "Diffuse disk on the top face (z = 0). Power is already coupled into the sample. Changing wavelength keeps custom optical coefficients fixed.",
  ],
  Detector: [
    "disk",
    [],
    "Circular aperture on the top face (z = 0). Full outward hemisphere with Lambertian collection.",
  ],
  Mesh: [
    "grid",
    ["meshType", "step", "refine", "contactStep", "contactDistance", "displayStep"],
    "The mesh follows material interfaces. Local sizing targets disk neighborhoods. Check convergence by refining both sizes.",
  ],
  Solver: [
    "play",
    ["solver", "reflectance"],
    "Uniform Robin faces. Effective diffuse reflectance applies to all six faces. SP3 and P3 require zero reflectance.",
  ],
  Studies: ["chart", [], ""],
  Results: ["book", [], "Validate the configuration or run a simulation to inspect diagnostics."],
};
const labels = {
  name: "Project name",
  sample: "Medium",
  width: "Side (mm)",
  depth: "Depth (mm)",
  baseAbsorption: "Base μa (mm⁻¹)",
  baseScattering: "Base μs′ (mm⁻¹)",
  index: "Refractive index",
  anisotropy: "Anisotropy g",
  thickness: "Top layer (mm)",
  layerAbsorption: "Layer μa (mm⁻¹)",
  layerScattering: "Layer μs′ (mm⁻¹)",
  wavelength: "Wavelength (nm)",
  power: "Power (mW)",
  meshType: "Mesh type",
  step: "Global size (mm)",
  refine: "Refine near",
  contactStep: "Contact size (mm)",
  contactDistance: "Distance (mm)",
  displayStep: "Display step (mm)",
  solver: "Transport",
  reflectance: "Reflectance",
};
const choices = {
  meshType: ["Tetrahedral", "Cartesian"],
  refine: ["Both", "Sources", "Detectors", "None"],
  sample: ["Uniform", "Layered", "Skin"],
  solver: ["P1", "SP3", "P3"],
  view: ["volume", "isosurfaces", "slices"],
};
let recovery = JSON.parse(localStorage.getItem("momentrt-recovery") || "[]");
let tabs = [],
  current,
  timeout;
function notify(text) {
  $("notice").textContent = text;
  $("notice").hidden = false;
  clearTimeout(timeout);
  timeout = setTimeout(() => ($("notice").hidden = true), 4000);
}
function home(show) {
  $("home").hidden = !show;
  $("mark").hidden = !show;
  $("back").disabled = show;
  $("editor").hidden = show;
  $("actions").hidden = show;
  $("resume").hidden = !current;
  if (show) {
    const copies = $("copies");
    copies.replaceChildren();
    if (recovery.length)
      button(copies, "Restore " + recovery.length + " unsaved project(s)", () => {
        const saved = recovery;
        recovery = [];
        for (const project of saved) {
          openProject(project);
          current.dirty = true;
        }
        render();
      });
    const recent = JSON.parse(localStorage.getItem("momentrt-recent") || "[]");
    for (const key of [...new Set([...recent, ...Object.keys(localStorage)])].filter(
      (k) => k.startsWith("momentrt:") && localStorage.getItem(k),
    )) {
      const row = document.createElement("div");
      row.className = "row";
      const preview = localStorage.getItem("preview:" + key);
      if (preview?.startsWith("data:image/")) {
        const image = new Image();
        image.src = preview;
        image.width = 68;
        row.append(image);
      }
      copies.append(row);
      button(row, key.slice(9), () => importText(localStorage.getItem(key)));
      button(row, "×", () => {
        localStorage.removeItem(key);
        localStorage.removeItem("preview:" + key);
        home(true);
      }).title = "Remove local copy";
    }
    $("savedHeading").hidden = copies.hidden = !copies.childElementCount;
  }
}
const types = { sources: "Source", detectors: "Detector", spheres: "Inclusion" };
const opticalPresets = [
  ["Phantom", 0.02, 1, "#77bafa"],
  ["Scattering layer", 0.04, 1.5, "#56d8bc"],
  ["Absorber", 0.25, 1.2, "#e99bc6"],
  ["Epidermis", 0.329, 3.75, "#f1b58a", 850],
  ["Dermis", 0.055, 1.85, "#da7a75", 850],
  ["Hypodermis", 0.04, 1.33, "#eab65d", 850],
];
function objectColor(type, item) {
  if (item.color) return item.color;
  if (type !== "spheres") return colors[type];
  return opticalPresets.find(([, a, b]) => item.absorption === a && item.scattering === b)?.[3] ?? colors.spheres;
}
const colors = { sources: "#ffac55", detectors: "#41dfc4", spheres: "#cb94ff" };
const keys = {
  sources: ["x", "y", "radius", "power"],
  detectors: ["x", "y", "radius"],
  spheres: ["x", "y", "z", "radius", "absorption", "scattering"],
};
Object.assign(labels, {
  x: "Center x (mm)",
  y: "Center y (mm)",
  z: "Depth z (mm)",
  radius: "Radius (mm)",
  absorption: "μa (mm⁻¹)",
  scattering: "μs′ (mm⁻¹)",
});
groups.Inclusion = ["box", []];
function normalize(input) {
  const { sourceX, detectorX, sourceRadius, detectorRadius, power, ...model } = structuredClone(input);
  // Projects saved before version 3 were solved on Cartesian grids.
  if (!("meshType" in model))
    Object.assign(model, {
      meshType: "Cartesian",
      refine: "None",
      contactStep: base.contactStep,
      contactDistance: base.contactDistance,
      displayStep: base.displayStep,
    });
  model.sources ??= [{ x: sourceX, y: 0, radius: sourceRadius, power }];
  model.detectors ??= [{ x: detectorX, y: 0, radius: detectorRadius }];
  model.spheres ??= [];
  return model;
}
function openProject(input) {
  const tab = {
    model: normalize(input),
    group: "Sample",
    index: 0,
    selection: null,
    view: "system",
    plots: {},
    displayRequest: 0,
    hidden: new Set(),

    selected: new Set(),
    state: "Ready",
    undo: [],
    redo: [],
    panel: "Energy",
  };
  tabs.push(tab);
  activate(tab);
}
function select(type, index = 0, changeView = true, view = "system") {
  if (type !== current.group && $("workspace").classList.contains("focus")) $("inspectorToggle").click();
  if (type !== current.selection || index !== current.index) current.selected.clear();
  current.drawLine = false;
  current.lineStart = null;
  scene.marker = null;
  current.group = types[type] || type;
  current.selection = types[type] ? type : null;
  current.index = index;
  if (changeView) current.view = type === "Mesh" ? "mesh" : view;
  render();
  $("inspectorScroll").scrollTop = 0;
  if (changeView) display(current.view);
  else scene.draw();
}
function remember() {
  current.undo.push(structuredClone(current.model));
  if (current.undo.length > 60) current.undo.shift();
  current.redo = [];
}
function edited() {
  current.selected.clear();
  current.thresholds = {};
  current.line = null;
  current.sourceIndex = 0;
  current.comparison = null;
  current.plots = {};
  current.study?.resume?.();
  current.study = null;
  current.view = current.group === "Mesh" ? "mesh" : "system";
  if (current.result?.grid)
    current.previous = { result: current.result, model: current.solvedModel, plots: current.solvedPlots };
  current.result = null;
  current.dirty = true;
  current.state = current.previous ? "Results outdated" : "Edited";
  render();
  display(current.view);
}
function restore(from, to) {
  if (!current || current.busy || !current[from].length) return;
  current[to].push(current.model);
  const previous = current.model;
  current.model = current[from].pop();
  current.model.view = previous.view;
  if (
    JSON.stringify({ ...physicalModel(previous), name: "" }) ===
    JSON.stringify({ ...physicalModel(current.model), name: "" })
  ) {
    current.dirty = true;
    render();
    scene.draw();
    return;
  }
  if (current.selection) {
    current.index = Math.max(0, Math.min(current.index, current.model[current.selection].length - 1));
  } else if (current.group !== "Mesh") {
    current.group = "Sample";
    current.selection = null;
  }
  current.hidden.clear();
  edited();
}
$("undo").onclick = () => restore("undo", "redo");
$("redo").onclick = () => restore("redo", "undo");
$("copyTab").onclick = () => openProject({ ...current.model, name: current.model.name + " copy" });
document.addEventListener("keydown", (event) => {
  if ($("editor").hidden || event.target.matches("input,select") || !(event.ctrlKey || event.metaKey)) return;
  if (document.querySelector("dialog[open]")) return;
  if (event.key.toLowerCase() === "z") {
    event.preventDefault();
    $(event.shiftKey ? "redo" : "undo").click();
  }
  if (event.key.toLowerCase() === "s") {
    event.preventDefault();
    $("save").click();
  }
});
const scene = new Workbench(
  $("scene"),
  (type, index) => {
    if (current.group === "Results" && type === "detectors") chooseDetector(index);
    else select(type, index, false);
  },
  (obj, item) => {
    if (Object.keys(item).every((key) => obj.item[key] === item[key])) return;
    remember();
    Object.assign(current.model[obj.type][obj.index], item);
    edited();
  },
);
function addObject(type, original) {
  const m = current.model,
    list = m[type];
  if (current.busy) return;
  if (list.length >= 16) return notify("Up to 16 objects of each type");
  remember();
  const radius = Math.min(0.65, m.width / 8, m.depth / 3);
  const item = original
    ? { ...original }
    : type === "spheres"
      ? { x: 0, y: 0, z: m.depth / 2, radius, absorption: 0.25, scattering: 1.2 }
      : { x: ((type === "sources" ? -1 : 1) * m.width) / 5, y: 0, radius, ...(type === "sources" ? { power: 1 } : {}) };
  if (list.length)
    item.y = Math.min(
      m.width / 2 - item.radius,
      Math.max(-m.width / 2 + item.radius, item.y + (item.y > 0 ? -1 : 1) * item.radius * 2.15),
    );
  if (item.label && list.some((entry) => entry.label === item.label)) item.label = item.label.slice(0, 24) + " copy";
  list.push(item);
  current.selection = type;
  current.group = types[type];
  current.index = list.length - 1;
  edited();
}
function activate(tab) {
  current = tab;
  if (!tab) localStorage.setItem("momentrt-recovery", JSON.stringify(recovery));
  home(!tab);
  if (tab) {
    render();
    display(tab.view);
  }
}
// Global and contact targets in mm. Higher angular orders have lower node limits.
const meshSizes = {
  P1: [
    [0.75, 0.45],
    [0.5, 0.35],
    [0.35, 0.2],
  ],
  SP3: [
    [0.75, 0.45],
    [0.5, 0.35],
    [0.43, 0.27],
  ],
  P3: [
    [0.9, 0.6],
    [0.65, 0.45],
    [0.5, 0.35],
  ],
};
function meshSummary() {
  statusLine();
  const panel = $("meshSummary"),
    stats = current.plots.stats;
  if (!panel) return;
  const { step, width, depth, solver } = current.model;
  const limit = { P1: 25000, SP3: 9000, P3: 2500 }[solver];
  panel.innerHTML = "<h5>Mesh statistics</h5>";
  if (!stats) {
    if (step > 0 && width > 0 && depth > 0) {
      const nodes = (Math.ceil(width / step) + 1) ** 2 * (Math.ceil(depth / step) + 1);
      panel.insertAdjacentHTML(
        "beforeend",
        '<div class="meshEstimate">Cartesian estimate <b>' + nodes.toLocaleString() + " nodes</b></div>",
      );
    }
    return;
  }
  panel.insertAdjacentHTML(
    "beforeend",
    `<div class="metrics"><div>Nodes<b>${stats.nodes.toLocaleString()}</b></div><div>Tetrahedra<b>${stats.elements.toLocaleString()}</b></div></div>
 <div class="nodeLimit" tabindex="0" data-info="nodeLimit"><span>${solver} node limit</span><span>${limit.toLocaleString()}</span>
 <progress value="${stats.nodes}" max="${limit}" aria-label="Nodes used"></progress></div>
 <dl><dt>Edge range</dt><dd>${+stats.edgeMin.toPrecision(3)} – ${+stats.edgeMax.toPrecision(3)} mm</dd>
 <dt>Mesh volume</dt><dd>${+stats.volume.toPrecision(6)} mm³</dd></dl>
 <div class="quality" tabindex="0" data-info="quality"><h5>Element quality</h5>
 ${[
   ["Minimum", stats.qualityMin],
   ["Median", stats.qualityMedian],
 ]
   .map(
     ([label, value]) =>
       `<div><span>${label}</span><progress aria-label="${label} quality" max="1" value="${value}"></progress><b>${value.toFixed(3)}</b></div>`,
   )
   .join("")}</div>`,
  );
}
function render() {
  try {
    localStorage.setItem(
      "momentrt-recovery",
      JSON.stringify([...recovery, ...tabs.filter((tab) => tab.dirty).map((tab) => tab.model)]),
    );
  } catch {
    notify("Recovery storage unavailable");
  }

  const { model, group, result, busy } = current;
  if (result?.grid && current.solvedModel) current.solvedModel = structuredClone(model);
  $("tabs").replaceChildren();
  for (const tab of tabs) {
    const row = document.createElement("div");
    row.className = "row";
    $("tabs").append(row);
    button(row, (tab.dirty ? "• " : "") + tab.model.name, () => activate(tab), current === tab);
    button(row, "×", () => {
      if (tab.dirty && !confirm("Close without saving changes?")) return;
      tab.controller?.abort();
      tab.study?.resume?.();
      tabs = tabs.filter((t) => t !== tab);
      activate(tab === current ? tabs.at(-1) : current);
    }).title = "Close project";
  }
  $("tabs").querySelector("[aria-pressed]")?.scrollIntoView({ block: "nearest", inline: "nearest" });
  statusLine();
  $("state").textContent = current.state;
  $("cancel").hidden = !current.controller;
  $("run").classList.toggle("running", !!current.controller);
  $("diagnostics").classList.toggle("outdated", !!current.previous && !result?.grid);
  $("run").disabled = $("check").disabled = !!busy;

  $("undo").disabled = busy || !current.undo.length;
  $("redo").disabled = busy || !current.redo.length;
  const fields = $("fields"),
    type = current.selection,
    idx = current.index;
  const target = type ? model[type][idx] : model;
  const sections = $("sections");
  sections.replaceChildren();
  for (const key of ["Sample", "sources", "detectors", "spheres", "Mesh", "Solver", "Results", "Studies"]) {
    const title = types[key] || key;
    const tab = button(
      sections,
      types[key] ? title + "s" : title,
      () => {
        const view = key === "Results" && result?.grid ? "solve" : "system";
        select(key, key === type ? idx : 0, true, view);
      },
      title === group,
    );
    tab.insertAdjacentHTML("afterbegin", icon(groups[title][0]));
    if (key === "Results") tab.disabled = !result;
  }
  sections.querySelector("[aria-pressed]")?.scrollIntoView({ block: "nearest", inline: "nearest" });
  fields.classList.toggle("measurements", group === "Results" && !!result?.grid);
  const sceneMenu = $("sceneMenu");
  $("sceneButton").hidden = group !== "Results" || !result?.grid;
  if ($("sceneButton").hidden && sceneMenu.matches(":popover-open")) sceneMenu.hidePopover();
  sceneMenu.replaceChildren();
  const studying = group === "Studies";
  $("workspace").classList.toggle("studying", studying);
  $("study").hidden = $("studyControls").hidden = !studying;
  $("fields").hidden = $("run").hidden = $("check").hidden = studying;
  if (studying) {
    $("heading").textContent = "Parameter study";
    $("viewport").classList.remove("expanded");
    $("visibility").hidden = true;
    renderStudy();
    return;
  }
  $("outputs").replaceChildren();
  $("outputs").hidden = group !== "Results" || !result?.grid;
  if (!$("outputs").hidden) {
    for (const [view, label] of [
      ["solve", "Fluence"],
      ...(current.plots.flux ? [["flux", "Flux"]] : []),
      ...(model.solver === "P1"
        ? [
            ["adjoint", "Adjoint"],
            ["banana", "Absorption sensitivity"],
          ]
        : []),
    ]) {
      button($("outputs"), label, () => select("Results", 0, true, view), current.view === view);
    }
  }
  const fluence = current.view === "solve";
  const scalar = !$("outputs").hidden && (fluence || ["adjoint", "banana"].includes(current.view));
  $("displayTools").hidden = !scalar;
  if (scalar) {
    const select = $("fieldDisplay");
    for (const option of select.options)
      option.hidden = option.disabled = !fluence && ["slices", "isosurfaces"].includes(option.value);
    const mode = fluence ? model.view : "volume";
    select.value = mode === "volume" && current.surfaces?.[current.view] ? "single" : mode;
    $("contrast").hidden = !model.spheres.length || mode !== "volume";
    $("contrast").setAttribute("aria-pressed", String(!!result.effect));
    $("isoValue").hidden = select.value !== "single";
    $("isoValue").value = current.thresholds?.[current.view] ?? "";
  }
  const headings = {
    Sample: "Sample properties",
    Mesh: "Mesh settings",
    Solver: "Transport settings",
    Results: result?.grid ? "Detector coupling" : "Validation report",
  };
  $("heading").textContent = type ? group + " properties" : headings[group];
  const visibility = $("visibility");
  visibility.hidden = group !== "Sample";
  if (!visibility.hidden) {
    const id = type ? type + idx : "Sample";
    const hidden = current.hidden.has(id);
    visibility.textContent = hidden ? "Show in 3D" : "Hide in 3D";
    visibility.onclick = () => {
      if (hidden) current.hidden.delete(id);
      else current.hidden.add(id);
      render();
      scene.draw();
    };
  }
  fields.replaceChildren();
  const inclusion = type === "spheres";
  fields.classList.toggle("inclusionEditor", inclusion);
  fields.classList.toggle("meshEditor", group === "Mesh");
  if (type) {
    const objects = document.createElement("div");
    objects.className = "objects";
    fields.append(objects);
    const add = button(objects, "+ Add", () => addObject(type));
    add.disabled = busy;
    add.title = "Add " + group;
    objects.prepend(document.createTextNode(group + "s · " + model[type].length));
    if (!target) {
      dashboard();
      return;
    }
    const list = document.createElement("div");
    list.className = "objectList";
    fields.append(list);
    for (const [i, item] of model[type].entries()) {
      const row = document.createElement("div");
      row.className = "objectRow";
      row.classList.toggle("active", i === idx);
      list.append(row);
      const id = type + i;
      const hidden = current.hidden.has(id);
      const eye = button(row, hidden ? "○" : "●", () => {
        if (hidden) current.hidden.delete(id);
        else current.hidden.add(id);
        render();
        scene.draw();
      });
      eye.style.color = objectColor(type, item);
      eye.title = hidden ? "Show in 3D" : "Hide in 3D";
      const title = item.label || group + " " + (i + 1);
      const pick = button(row, title, () => {
        if (i !== idx) select(type, i);
      });
      pick.title = "Select · double-click the active object to rename";
      pick.ondblclick = () => rename.click();
      const menu = document.createElement("details");
      menu.innerHTML = "<summary aria-label='Object actions'>•••</summary><div></div>";
      row.append(menu);
      const actions = menu.lastChild;
      const rename = button(actions, "Rename", () => {
        menu.open = false;
        const input = document.createElement("input");
        input.maxLength = 32;
        input.value = title;
        pick.replaceWith(input);
        input.select();
        input.onkeydown = (e) => {
          if (e.key === "Escape") {
            input.value = title;
            input.blur();
          }
          if (e.key === "Enter") input.blur();
        };
        input.onblur = () => {
          if (input.value.trim() && title !== input.value.trim()) {
            remember();
            item.label = input.value.trim();
            current.dirty = true;
            scene.draw();
          }
          render();
        };
      });
      rename.disabled = busy;
      button(actions, "Duplicate", () => addObject(type, item)).disabled = busy;
      button(actions, "Copy", () => {
        objectClipboard = { type, item: { ...item } };
        menu.open = false;
        notify("Copied " + title);
      });
      button(actions, "Delete", () => {
        remember();
        model[type].splice(i, 1);
        current.hidden.clear();
        current.index = Math.max(0, Math.min(idx, model[type].length - 1));
        edited();
      }).disabled = busy || (type !== "spheres" && model[type].length === 1);
    }
    if (objectClipboard) button(objects, "Paste", pasteObject).disabled = busy;
  }
  const skin = model.sample === "Skin";
  const names = type ? [...(type === "sources" ? ["wavelength"] : []), ...keys[type]] : groups[group][1];
  let sampleLibrary;
  const optical = inclusion ? document.createElement("section") : null;
  const geometry = inclusion ? document.createElement("section") : null;
  if (inclusion) {
    optical.className = "inclusionOptics";
    optical.innerHTML = "<h5>Optical properties</h5>";
    geometry.className = "inclusionGeometry";
    geometry.innerHTML = "<h5>Geometry (mm)</h5>";
    fields.append(optical, geometry);
  }
  if ((group === "Sample" && !skin) || inclusion) {
    const library = optical ?? document.createElement("details");
    if (!inclusion)
      library.innerHTML =
        "<summary>Optical coefficient presets</summary><p>Illustrative μa and μs′ in mm⁻¹. Index and phase settings are unchanged.</p>";
    for (const region of type ? ["sphere"] : model.sample === "Layered" ? ["base", "layer"] : ["base"]) {
      const label = document.createElement("label");
      label.textContent = region === "layer" ? "Upper layer" : region === "sphere" ? "Preset" : "Background";
      const menu = document.createElement("select");
      menu.dataset.info = "preset";
      menu.disabled = busy;
      const placeholder = new Option("Custom", "");
      placeholder.disabled = true;
      menu.add(placeholder);
      const presets = opticalPresets.filter((p) => !p[4] || p[4] === model.wavelength).map((p) => p.slice(0, 3));
      const saved = JSON.parse(localStorage.getItem("momentrt-materials") || "[]");
      presets.push(...saved.filter((entry) => entry[3] === model.wavelength));
      presets.forEach(([name, a, b], i) => {
        menu.add(new Option(inclusion ? name : name + " · " + a + ", " + b, String(i)));
      });
      {
        const match = presets.findLastIndex(
          ([, absorption, scattering]) =>
            target[type ? "absorption" : region + "Absorption"] === absorption &&
            target[type ? "scattering" : region + "Scattering"] === scattering,
        );
        menu.selectedIndex = match + 1;
      }
      menu.onchange = () => {
        if (!menu.value) return;
        remember();
        const [, a, b] = presets[+menu.value];
        target[type ? "absorption" : region + "Absorption"] = a;
        target[type ? "scattering" : region + "Scattering"] = b;
        edited();
      };
      label.append(menu);
      library.append(label);
      const absorption = type ? "absorption" : region + "Absorption",
        scattering = type ? "scattering" : region + "Scattering";
      const materialActions = document.createElement("div");
      materialActions.className = "materialActions";
      library.append(materialActions);
      const store = button(
        materialActions,
        region === "layer" ? "Save upper layer…" : region === "base" ? "Save background…" : "Save material…",
        () => {
          const name = prompt("Name this coefficient pair at " + model.wavelength + " nm")?.trim();
          if (!name) return;
          if (
            saved.some((e) => e[0] === name && e[3] === model.wavelength) &&
            !confirm("Replace saved material " + name + "?")
          )
            return;
          const entries = saved.filter((entry) => entry[0] !== name || entry[3] !== model.wavelength);
          entries.push([name, target[absorption], target[scattering], model.wavelength]);
          localStorage.setItem("momentrt-materials", JSON.stringify(entries));
          render();
        },
      );
      store.disabled = busy;
      if (menu.selectedIndex > 0 && presets[menu.selectedIndex - 1].length === 4)
        button(materialActions, "Remove preset", () => {
          localStorage.setItem(
            "momentrt-materials",
            JSON.stringify(saved.filter((e) => e !== presets[menu.selectedIndex - 1])),
          );
          render();
        });
    }
    if (!inclusion) sampleLibrary = library;
  }
  for (const key of names) {
    if (group === "Mesh") {
      if (model.meshType === "Cartesian" && !["meshType", "step"].includes(key)) continue;
      if (model.refine === "None" && ["contactStep", "contactDistance"].includes(key)) continue;
      if (key === "step") {
        const presets = document.createElement("div");
        presets.id = "meshPresets";
        presets.setAttribute("role", "group");
        presets.setAttribute("aria-label", "Mesh resolution");
        const local = model.meshType === "Tetrahedral" && model.refine !== "None";
        const sizes = meshSizes[model.solver];
        const selected = sizes.findIndex(
          ([step, contact]) => step === model.step && (!local || contact === model.contactStep),
        );
        fields.insertAdjacentHTML(
          "beforeend",
          "<h5>Resolution" + (selected < 0 ? "<span>Custom</span>" : "") + "</h5>",
        );
        fields.append(presets);
        for (const [i, name] of ["Coarse", "Medium", "Fine"].entries()) {
          const [step, contactStep] = sizes[i];
          const pick = button(presets, name, () => {
            if (i === selected || current.busy) return;
            remember();
            model.step = step;
            if (local) model.contactStep = contactStep;
            edited();
          });
          pick.setAttribute("aria-pressed", String(i === selected));
          pick.disabled = !!busy;
          pick.title = name + " · " + step + " mm" + (local ? " / " + contactStep + " mm at contacts" : "");
          const n = [2, 3, 5][i],
            d = 30 / n;
          let path = "";
          for (let j = 0; j < n; j++) {
            path += "M" + j * d + " 0v30M0 " + j * d + "h30";
            if (model.meshType === "Tetrahedral")
              for (let k = 0; k < n; k++) path += "M" + j * d + " " + k * d + "l" + d + " " + d;
          }
          pick.insertAdjacentHTML(
            "afterbegin",
            `<svg viewBox="-1 -1 32 32" width="19" height="19" aria-hidden="true"><path d="${path}M30 0V30H0" stroke="currentColor" fill="none" stroke-width="1.25"/></svg>`,
          );
        }
      }
      if (key === "refine") fields.insertAdjacentHTML("beforeend", "<h5>Contact refinement</h5>");
    }
    if (skin && group === "Sample" && !["name", "sample", "width", "depth", "anisotropy"].includes(key)) continue;
    if (skin && key === "anisotropy" && !model.spheres.length) continue;
    if (model.sample !== "Layered" && (key.startsWith("layer") || key === "thickness")) continue;
    const property = key === "wavelength" ? model : target;
    const label = document.createElement("label");
    label.dataset.setting = key;
    label.textContent = skin && key === "anisotropy" ? "Inclusion g" : labels[key];
    const input = document.createElement(choices[key] ? "select" : "input");
    if (choices[key]) for (const option of choices[key]) input.add(new Option(option, option));
    else if (key !== "name") {
      input.type = "number";
      input.step = "any";
    }
    input.value = property[key];
    if (key === "name") input.maxLength = 80;
    input.onkeydown = (event) => {
      if (event.key === "Enter") input.blur();
    };
    input.disabled = busy || (skin && key === "wavelength") || (key === "reflectance" && model.solver !== "P1");
    input.onchange = () => {
      if (!input.value.trim() || !input.validity.valid) {
        input.value = property[key];
        notify("Enter a valid value");
        return;
      }
      remember();
      property[key] = input.type === "number" ? input.valueAsNumber : input.value.trim();
      if (model.sample === "Skin") model.wavelength = 850;
      if (model.solver !== "P1") model.reflectance = 0;
      if (key === "name") {
        current.dirty = true;
        render();
        return;
      }
      edited();
    };
    if (group === "Mesh" && key === "displayStep") {
      const details = document.createElement("details");
      const tab = current;
      details.open = !!tab.displayGridOpen;
      details.ontoggle = () => {
        if (details.isConnected) tab.displayGridOpen = details.open;
      };
      details.innerHTML = "<summary>Display grid</summary>";
      label.append(input);
      details.append(label);
      fields.append(details);
    } else if (inclusion) {
      const coefficient = key === "absorption" || key === "scattering";
      label.textContent = {
        absorption: "Absorption μa",
        scattering: "Reduced scattering μs′",
        x: "Center X",
        y: "Center Y",
        z: "Depth Z",
        radius: "Radius",
      }[key];
      const quantity = document.createElement("span");
      quantity.className = "quantity";
      quantity.append(input);
      const unit = document.createElement("span");
      unit.textContent = coefficient ? "mm⁻¹" : "mm";
      quantity.append(unit);
      label.append(quantity);
      (coefficient ? optical : geometry).append(label);
    } else {
      label.append(input);
      fields.append(label);
    }
  }
  if (inclusion) optical.append(optical.querySelector(".materialActions"));
  if (sampleLibrary) fields.querySelector('[data-setting="baseAbsorption"]')?.before(sampleLibrary);
  if (type) {
    const coordinates = document.createElement("section");
    coordinates.className = "coordinates";
    const first = fields.querySelector("[data-setting=x]");
    first.before(coordinates);
    for (const key of inclusion ? ["x", "y", "z"] : ["x", "y"]) {
      const label = fields.querySelector("[data-setting=" + key + "]");
      label.firstChild.textContent = key.toUpperCase();
      if (inclusion) label.querySelector(".quantity span").remove();
      coordinates.append(label);
    }
    if (!inclusion) coordinates.insertAdjacentHTML("beforebegin", "<h5>Position (mm)</h5>");
    geometryTools(fields, type, idx);
  }
  if (group === "Results" && result) {
    const detector = result.detector ?? "D1";
    if (result.readings) {
      const total = result.energy.incoming_power;
      const peak = Math.max(...Object.values(result.readings).map(Math.abs));
      const coupling = document.createElement("section");
      coupling.className = "coupling";
      coupling.innerHTML =
        '<table aria-label="Detector coupling"><thead><tr><th>Detector</th><th>µW</th><th>Share</th><th>dB</th></tr></thead><tbody></tbody></table>';
      fields.append(coupling);
      const body = coupling.querySelector("tbody");
      for (const [name, power] of Object.entries(result.readings)) {
        const index = Number(name.slice(1)) - 1;
        const item = model.detectors[index];
        const row = body.insertRow();
        row.dataset.detector = name;
        row.classList.toggle("picked", name === detector);
        const first = document.createElement("th");
        first.scope = "row";
        row.append(first);
        const pick = button(first, name, null);
        pick.setAttribute("aria-pressed", String(name === detector));
        pick.setAttribute("aria-label", "Select " + name + (item.label ? " · " + item.label : ""));
        if (item.label) {
          const label = document.createElement("small");
          label.textContent = item.label;
          pick.append(label);
        }
        row.insertCell().textContent = +power.toPrecision(5);
        row.insertCell().textContent = total > 0 ? +((100 * power) / total).toPrecision(4) + "%" : "—";
        row.insertCell().textContent = power > 0 && total > 0 ? (10 * Math.log10(power / total)).toFixed(2) : "—";
        row.style.setProperty("--signal", (100 * Math.abs(power)) / (peak || 1) + "%");
        row.style.setProperty("--contact", objectColor("detectors", item));
        row.onclick = () => {
          if (current.result.detector === name) return;
          const keyboard = pick.matches(":focus-visible");
          chooseDetector(index);
          if (keyboard) fields.querySelector('[data-detector="' + name + '"] button')?.focus({ preventScroll: true });
        };
      }
      coupling.scrollTop = Math.max(0, body.querySelector(".picked").offsetTop - 78);
      const input = document.createElement("div");
      input.className = "inputPower";
      input.textContent = "Injected power";
      const amount = document.createElement("b");
      amount.textContent = +total.toPrecision(5) + " µW";
      input.append(amount);
      fields.append(input);
    }
    const volumeView =
      ["adjoint", "banana"].includes(current.view) || (current.view === "solve" && model.view === "volume");
    if (result.effect && volumeView) {
      const summary = document.createElement("section");
      summary.id = "contrastSummary";
      fields.append(summary);
      const sensitivity = current.view !== "solve";
      const entry = sensitivity ? result.sensitivity : result;
      const key = sensitivity ? current.view : "grid";
      const original = sensitivity ? entry?.data?.[key] : result.grid;
      const reference = entry?.baseline?.[key];
      if (original && reference && (!sensitivity || entry.name === (result.detector ?? "D1"))) {
        contrastSummary(summary, current, original, reference);
      }
    }
    if (result.grid) {
      $("comparisonTools").replaceChildren();
      if (volumeView) comparisonTools($("comparisonTools"));
      geometryPanel(sceneMenu, current);
      const { grid } = result,
        { width, depth } = model,
        [nx, ny, nz] = grid.shape;
      const banana = current.view === "banana";
      const data = result.sensitivity?.name === detector ? result.sensitivity.data : null;
      const sensitivity = banana || current.view === "adjoint";
      const flux = current.view === "flux";
      const exportBox = document.createElement("section");
      exportBox.className = "fieldExport";
      exportBox.innerHTML = "<h5>Raw data</h5><div><strong></strong><small></small></div>";
      exportBox.querySelector("strong").textContent = sensitivity
        ? (banana ? "Sensitivity" : "Adjoint") + " · " + detector
        : flux
          ? "Flux"
          : "Fluence";
      const source = exportBox.querySelector("small");
      source.textContent =
        sensitivity && !data?.[current.view]
          ? "Awaiting field"
          : flux
            ? result.flux.samples.length.toLocaleString() + " samples · W/m²"
            : banana
              ? data.elements.length.toLocaleString() + " elements · mm⁻²"
              : (sensitivity ? data.nodes.length : (result.nodes?.length ?? grid.values.length)).toLocaleString() +
                " nodes" +
                (sensitivity ? "" : " · W/m²");
      fields.append(exportBox);
      if (sensitivity && data?.[current.view]) {
        button(exportBox, banana ? "Element CSV" : "Nodal CSV", () => {
          const header = banana
            ? "x_mm,y_mm,z_mm,volume_mm3,relative_absorption_density_mm-2"
            : "x_mm,y_mm,z_mm,adjoint";
          download(
            detector + "-" + (banana ? "banana" : "adjoint") + ".csv",
            [header, ...(banana ? data.elements : data.nodes).map((row) => row.join(","))].join("\n"),
            "text/csv",
          );
        }).dataset.export = "true";
      }
      if (["solve", "flux"].includes(current.view))
        button(exportBox, current.view === "flux" ? "Flux CSV" : "Fluence CSV", () => {
          if (current.view === "flux") {
            const rows = result.flux.samples.map((row) => row.join(","));
            download("flux-samples.csv", ["x_mm,y_mm,z_mm,Jx_W_m2,Jy_W_m2,Jz_W_m2", ...rows].join("\n"), "text/csv");
            return;
          }
          const content = ["x_mm,y_mm,z_mm,fluence_W_m2"];
          if (result.nodes) {
            for (const row of result.nodes) content.push(row.join(","));
          } else
            grid.values.forEach((value, k) =>
              content.push(
                [
                  width * (Math.floor(k / (ny * nz)) / (nx - 1) - 0.5),
                  width * ((Math.floor(k / nz) % ny) / (ny - 1) - 0.5),
                  (depth * (k % nz)) / (nz - 1),
                  value,
                ].join(","),
              ),
            );
          download("fluence.csv", content.join("\n"), "text/csv");
        }).dataset.export = "true";

      const csv = exportBox.querySelector("button");
      if (csv) {
        csv.title = csv.textContent;
        csv.setAttribute("aria-label", csv.textContent);
        csv.innerHTML = icon("drive") + " CSV";
      }
      const warnings = resultWarnings(result.report);
      const checks = document.createElement("details");
      checks.className = "resultChecks";
      checks.open = !!current.checksOpen;
      const tab = current;
      checks.ontoggle = () => {
        if (checks.isConnected) tab.checksOpen = checks.open;
      };
      checks.innerHTML = '<summary data-info="resultChecks">Diagnostics<span></span></summary>';
      const badge = checks.querySelector("span");
      badge.textContent = warnings.length
        ? warnings.length + (warnings.length === 1 ? " warning" : " warnings")
        : "No warnings";
      if (warnings.length) badge.className = "hasWarnings";
      for (const line of warnings) {
        const note = document.createElement("p");
        note.className = "warning";
        note.textContent = line.slice(8).trim();
        checks.append(note);
      }
      const stats = document.createElement("dl");
      for (const [name, value] of [
        ["FEM nodes", result.mesh.stats.nodes.toLocaleString()],
        ["Tetrahedra", result.mesh.stats.elements.toLocaleString()],
        [grid.interpolated ? "Interpolated grid" : "Grid", grid.shape.join(" × ")],
        ["Linear residual", result.linearResidual?.toExponential(2)],
        ["Adjoint residual", sensitivity ? data?.residual?.toExponential(2) : null],
      ]) {
        if (value == null) continue;
        const key = document.createElement("dt"),
          reading = document.createElement("dd");
        key.textContent = name;
        reading.textContent = value;
        stats.append(key, reading);
      }
      checks.append(stats);
      button(checks, "Full diagnostics", () => $("diagnostics").click());
      fields.append(checks);
    } else {
      const report = document.createElement("pre");
      report.textContent = result.report;
      fields.append(report);
    }
  } else if (!inclusion) {
    const note = document.createElement("p");
    note.textContent =
      skin && group === "Sample"
        ? "Shimojo at 850 nm · Epidermis 0.20 mm, dermis 1.50 mm, then hypodermis. Clipped at sample depth."
        : groups[group][2];
    if (group === "Mesh") {
      fields.insertAdjacentHTML("beforeend", '<section id="meshSummary" aria-live="polite"></section>');
      meshSummary();
    }
    if ((skin && group === "Sample") || group === "Solver") fields.append(note);
  }
  dashboard();
}
function dashboard() {
  const box = $("dashboard"),
    result = current.result;
  // Reuse the chart while Plotly finishes asynchronous axis layout.
  profileChart.removeAllListeners?.("plotly_click");
  profileChart.removeAllListeners?.("plotly_hover");
  profileChart.removeAllListeners?.("plotly_unhover");
  box.replaceChildren();
  $("viewport").classList.toggle(
    "expanded",
    current.group === "Results" && !!current.expanded && !current.collapsed && !!result?.grid,
  );
  box.hidden = !result?.grid || current.group !== "Results";
  $("splitter").hidden = box.hidden || !!current.collapsed;
  box.classList.toggle("crossSection", current.panel === "Section");
  box.classList.toggle("collapsed", !!current.collapsed);
  const height = current.panelHeights?.[current.panel];
  box.style.height = height ? height + "px" : "";
  if (box.hidden) return;
  const { energy } = result;
  const header = document.createElement("div");
  header.className = "analysisHeader";
  header.innerHTML = '<nav aria-label="Analysis"></nav>';
  const nav = header.firstChild;
  box.append(header);
  const expand = button(header, "", () => {
    current.expanded = !current.expanded;
    current.collapsed = false;
    dashboard();
    scene.draw();
  });
  expand.title = current.expanded ? "Restore" : "Expand";
  expand.dataset.info = expand.title;
  expand.setAttribute("aria-label", expand.title);
  expand.innerHTML = icon(current.expanded ? "restore" : "expand");
  const collapse = button(header, "", () => {
    current.collapsed = !current.collapsed;
    current.expanded = false;
    dashboard();
    scene.draw();
  });
  collapse.title = current.collapsed ? "Show results" : "Collapse results";
  collapse.setAttribute("aria-label", collapse.title);
  collapse.setAttribute("aria-expanded", String(!current.collapsed));
  collapse.dataset.info = "toggleResults";
  collapse.innerHTML = icon(current.collapsed ? "up" : "down");
  nav.onscroll = () => {
    if (nav.isConnected && current) current.analysisScroll = nav.scrollLeft;
  };
  requestAnimationFrame(() => {
    if (!nav.isConnected || !current) return;
    nav.scrollLeft = current.analysisScroll ?? 0;
    const active = nav.querySelector('[aria-pressed="true"]');
    if (!active) return;
    const offset = active.getBoundingClientRect().left - nav.getBoundingClientRect().left;
    if (offset < 0) nav.scrollLeft += offset;
    else if (offset + active.offsetWidth > nav.clientWidth)
      nav.scrollLeft += offset + active.offsetWidth - nav.clientWidth;
  });
  for (const key of [
    "Energy",
    "Coupling",
    "Matrix",
    "Separation",
    "Depth",
    "Line",
    "Radial",
    ...(["solve", "banana", "adjoint"].includes(current.view) ? ["Section"] : []),
  ])
    button(
      nav,
      key,
      () => {
        current.collapsed = false;
        current.drawLine = false;
        current.lineStart = null;
        scene.marker = null;
        current.panel = key;
        scene.draw();
        dashboard();
      },
      current.panel === key,
    );
  if (current.collapsed) return;
  if (current.panel !== "Energy") {
    const tools = document.createElement("div");
    tools.className = "analysisTools";
    box.append(tools);
  }
  if (current.panel === "Matrix") return matrixPanel(box, current);
  if (current.panel === "Section") {
    if (current.view === "flux") {
      current.panel = "Energy";
      return dashboard();
    }
    return sectionPanel(box, current);
  }
  const {
    incoming_power: total,
    absorbed_power: absorbed,
    escaping_power: escaping,
    residual_power: residual,
  } = energy;
  if (current.panel !== "Energy") return plotAnalysis(box, current.panel);
  const summary = document.createElement("div");
  summary.className = "energySummary";
  for (const [name, value] of Object.entries({
    Injected: total,
    Absorbed: absorbed,
    Escaping: escaping,
    Residual: residual,
  })) {
    const power = name === "Residual" ? value.toExponential(2) : +value.toPrecision(5);
    const share =
      total > 0 && (name === "Absorbed" || name === "Escaping") ? ((value / total) * 100).toFixed(2) + "%" : "";
    summary.insertAdjacentHTML(
      "beforeend",
      `<div><span>${name}</span><b>${power} <small>µW</small></b><em>${share}</em></div>`,
    );
  }
  box.append(summary);
  if (total > 0 && absorbed >= 0 && escaping >= 0)
    box.insertAdjacentHTML(
      "beforeend",
      `<div class="balance"><i style="width:${(100 * absorbed) / total}%"></i><i style="width:${(100 * escaping) / total}%"></i></div>`,
    );
}
function download(name, content, type) {
  const link = document.createElement("a");
  link.download = name;
  link.href = URL.createObjectURL(new Blob([content], { type }));
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}
async function evaluate(tab, action, detector, reference = false) {
  // The volume figure supplies the complete grid, level controls and contact
  // overlays for every Fluence display, including projects saved on Slices.
  const project = physicalModel(tab.model);
  if (action === "solve" && !reference) project.view = "volume";
  const stream = action === "solve" && !reference && !!tab.controller;
  const response = await fetch("/evaluate", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    signal: stream ? tab.controller.signal : undefined,
    body: JSON.stringify({ action, project, detector, reference, stream, activeSource: tab.activeSource }),
  });
  if (stream && response.ok && response.headers.get("content-type").includes("ndjson")) {
    let buffer = "";
    for await (const part of response.body.pipeThrough(new TextDecoderStream())) {
      const lines = (buffer + part).split("\n");
      buffer = lines.pop();
      for (const line of lines) {
        if (!line) continue;
        const message = JSON.parse(line);
        if (message.error) throw Error(message.error);
        if (message.result) return message.result;
        tab.state = message.stage + "…";
        if (current === tab) $("state").textContent = tab.state;
      }
    }
    throw Error("Simulation interrupted");
  }
  const data = await response.json();
  if (!response.ok) throw Error(data.error || "Simulation failed");
  return data;
}
async function display(view) {
  const tab = current,
    plots = tab.plots;
  tab.view = view;
  tab.iso = !!tab.surfaces?.[view];
  tab.threshold = tab.thresholds?.[view] ?? null;
  scene.unpair();
  if (tab.group === "Studies") return;
  $("meshViews").hidden = view !== "mesh" || tab.model.meshType !== "Tetrahedral";
  $("meshFace").setAttribute("aria-pressed", String(!!tab.topMesh));
  $("mesh3D").setAttribute("aria-pressed", String(!tab.topMesh));
  const request = ++tab.displayRequest;
  const active = () => current === tab && tab.plots === plots && tab.view === view && tab.displayRequest === request;
  $("message").textContent = "";
  const sensitivity = ["adjoint", "banana"].includes(view);
  const custom =
    sensitivity || view === "system" || view === "flux" || (view === "solve" && tab.model.view === "volume");
  $("camera").hidden = $("stage").hidden = !custom;
  $("plot").hidden = custom;
  $("colorTools").hidden = !custom || !(sensitivity || view === "solve");
  if (custom) {
    try {
      if (!(tab.model.width > 0 && tab.model.depth > 0)) throw Error("Enter positive sample dimensions.");
      const result = tab.result;
      let field = view === "solve" ? result.grid : null;
      if (sensitivity) {
        const name = result.detector ?? "D1";
        if (result.sensitivity?.name !== name)
          result.sensitivity = { name, pending: evaluate(tab, "sensitivity", name) };
        const entry = result.sensitivity;
        if (!entry.data) {
          $("stage").hidden = true;
          $("message").textContent = "Solving for " + name + "…";
          try {
            entry.data = await entry.pending;
          } catch (error) {
            if (result.sensitivity !== entry || tab.result !== result) return;
            result.sensitivity = null;
            throw error;
          }
        }
        if (!active() || tab.result !== result || result.sensitivity !== entry) return;
        render();
        $("message").textContent = "";
        field = entry.data[view];
        if (!field)
          throw Error(
            entry.data.valid ? "Absorption sensitivity requires positive detected power." : entry.data.report,
          );
      }
      if (field && result.effect) {
        const owner = sensitivity ? result.sensitivity : result;
        if (!owner.reference) {
          $("stage").hidden = true;
          $("message").textContent = "Solving without inclusions…";
          owner.reference = evaluate(tab, sensitivity ? "sensitivity" : "solve", result.detector ?? "D1", true).catch(
            (error) => {
              owner.reference = null;
              throw error;
            },
          );
        }
        const baseline = await owner.reference;
        if (!active() || tab.result !== result) return;
        const reference = baseline[sensitivity ? view : "grid"];
        if (!reference) throw Error(baseline.valid ? "Reference requires positive detector power." : baseline.report);
        owner.baseline = baseline;
        const summary = $("contrastSummary");
        if (summary) contrastSummary(summary, tab, field, reference);
        const values = field.values.map((value, i) => value - reference.values[i]);
        field = { ...field, values, signed: true, effect: true, nodalMinimum: 0 };
      }
      $("stage").hidden = false;
      $("message").textContent = "";
      if (field && tab.comparison && !result.effect) {
        const reference = tab.comparison;
        const previous = reference.result;
        if (
          !tabs.includes(reference) ||
          !previous?.grid ||
          reference.model.width !== tab.model.width ||
          reference.model.depth !== tab.model.depth
        )
          throw Error("Choose a solved reference of the same dimensions.");
        let other = previous.grid;
        if (sensitivity) {
          const name = result.detector ?? "D1";
          if (previous.sensitivity?.name !== name)
            previous.sensitivity = { name, pending: evaluate(reference, "sensitivity", name) };
          const entry = previous.sensitivity;
          $("message").textContent = "Solving reference…";
          entry.data ??= await entry.pending;
          if (!active() || previous !== reference.result) return;
          $("message").textContent = "";
          other = entry.data[view];
          if (!other) throw Error("Reference sensitivity unavailable.");
        }
        if (tab.compareMode === "Split") {
          scene.pair(reference, other);
        } else {
          const [nx, ny, nz] = field.shape;
          const relative = tab.compareMode === "Relative";
          const values = field.values.map((v, i) => {
            const baseline = sampleGrid(
              other,
              Math.floor(i / (ny * nz)) / (nx - 1),
              (Math.floor(i / nz) % ny) / (ny - 1),
              (i % nz) / (nz - 1),
            );
            if (relative && baseline === 0)
              throw Error("Relative change is undefined at zero reference values. Use Difference.");
            return relative ? (100 * (v - baseline)) / baseline : v - baseline;
          });
          field = { ...field, values, unit: relative ? "%" : field.unit, effect: true, signed: true, nodalMinimum: 0 };
        }
      }
      scene.show(tab, field);
      if (field) dashboard();
      return;
    } catch (error) {
      if (!active()) return;
      if (view !== "solve" || tab.result?.effect || tab.comparison) {
        $("message").textContent = error.message;
        return;
      }
      notify(error.message + " Using Plotly.");
      $("camera").hidden = $("stage").hidden = true;
      $("plot").hidden = false;
    }
  }
  try {
    if (!plots[view]) {
      $("message").textContent = "Building preview…";
      const data = await evaluate(tab, view);
      if (view === "mesh") {
        if (!plots.mesh) {
          plots.mesh = data.figure;
          plots.stats = data.stats;
          plots.surface = data.surface;
        }
        if (current === tab && tab.plots === plots) meshSummary();
      } else plots[view] = data.figure;
    }
    if (!active()) return;
    const { data, layout } = structuredClone(plots[view]);
    const style = getComputedStyle(document.documentElement);
    const color = style.getPropertyValue("--ink"),
      line = style.getPropertyValue("--line");
    Object.assign(layout, {
      autosize: true,
      width: undefined,
      height: undefined,
      paper_bgcolor: "transparent",
      plot_bgcolor: "transparent",
      font: { color, size: 12 },
      margin: { t: 52, b: 40, l: 6, r: 6 },
      legend: { orientation: "h", x: 0, y: -0.04, bgcolor: "transparent", font: { color } },
      title: { ...layout.title, font: { color, size: 14 }, x: 0.03 },
    });
    layout.scene.bgcolor = "transparent";
    for (const axis of ["xaxis", "yaxis", "zaxis"])
      Object.assign(layout.scene[axis], {
        backgroundcolor: style.getPropertyValue("--area"),
        gridcolor: line,
        color,
        tickfont: { color },
      });
    if (view === "solve") {
      const mode = tab.model.view;
      if (mode === "isosurfaces") {
        data[0].type = "isosurface";
        data[0].opacity = 0.5;
        const slider = layout.sliders?.find((slider) => slider.currentvalue?.prefix === "Surface opacity: ");
        if (slider) slider.active = slider.steps.findIndex((step) => step.args[0].opacity[0] === 0.5);
      }
      if (mode === "slices") {
        const { shape, values } = tab.result.grid;
        const { width, depth } = tab.model;
        const volume = data[0];
        const planes = [];
        for (let axis = 0; axis < 3; axis++) {
          const [row, column] = [0, 1, 2].filter((i) => i !== axis);
          const indices = [0, 0, 0];
          indices[axis] = Math.floor(shape[axis] / 2);
          const plane = {
            type: "surface",
            name: "xyz"[axis] + " slice",
            x: [],
            y: [],
            z: [],
            surfacecolor: [],
            colorscale: volume.colorscale,
            colorbar: volume.colorbar,
            showscale: axis === 0,
            cmin: volume.isomin,
            cmax: volume.isomax,
            hovertemplate: volume.hovertemplate,
          };
          for (let i = 0; i < shape[row]; i++) {
            indices[row] = i;
            const x = [],
              y = [],
              z = [],
              samples = [];
            for (let j = 0; j < shape[column]; j++) {
              indices[column] = j;
              const [ix, iy, iz] = indices;
              x.push(width * (ix / (shape[0] - 1) - 0.5));
              y.push(width * (iy / (shape[1] - 1) - 0.5));
              z.push((depth * iz) / (shape[2] - 1));
              samples.push(values[(ix * shape[1] + iy) * shape[2] + iz]);
            }
            plane.x.push(x);
            plane.y.push(y);
            plane.z.push(z);
            plane.surfacecolor.push(samples);
          }
          plane.customdata = plane.surfacecolor;
          planes.push(plane);
        }
        data.splice(
          0,
          data.length,
          ...planes,
          ...data.filter((trace) => trace.legendgroup?.startsWith("momentrt-overlay-")),
        );
        layout.sliders = [];
      }
      layout.title.text = layout.title.text.replace("— volume", "— " + mode);
      layout.uirevision = tab.model.name;
      appendPlotGeometry(tab, data);
    }
    if (view === "mesh" && tab.model.meshType === "Tetrahedral") {
      const edges = data.find((trace) => trace.name === "Tetrahedral edges");
      edges.line.color = document.documentElement.classList.contains("light") ? "#126697" : "#6bbcff";
      edges.opacity = 0.28;
      data[0].opacity = 0.07;
      layout.showlegend = false;
      layout.scene.aspectmode = "data";
      layout.scene.camera = { projection: { type: "orthographic" }, eye: { x: 1.55, y: 1.55, z: 1.35 } };
      layout.title.text = layout.title.text.split("; ").at(-1);
      if (tab.topMesh) {
        const x = [],
          y = [];
        for (const triangle of plots.surface) {
          for (const [a, b] of [...triangle, triangle[0]]) {
            x.push(a);
            y.push(b);
          }
          x.push(null);
          y.push(null);
        }
        data.length = 0;
        data.push({
          type: "scatter",
          mode: "lines",
          x,
          y,
          line: { color: edges.line.color, width: 1 },
          opacity: 0.65,
          hoverinfo: "skip",
        });
        for (const type of ["sources", "detectors"]) {
          tab.model[type].forEach(({ x, y, radius }, i) => {
            const theta = Array.from({ length: 97 }, (_, k) => (Math.PI * k) / 48);
            const name = types[type] + " " + (i + 1);
            data.push({
              type: "scatter",
              mode: "lines",
              name,
              x: theta.map((t) => x + radius * Math.cos(t)),
              y: theta.map((t) => y + radius * Math.sin(t)),
              line: { color: objectColor(type, tab.model[type][i]), width: 2.5 },
              fill: "toself",
              fillcolor: objectColor(type, tab.model[type][i]) + "35",
              hovertemplate: name + "<extra></extra>",
            });
            data.push({
              type: "scatter",
              mode: "text",
              x: [x],
              y: [y],
              text: [name[0] + (i + 1)],
              textfont: { color, size: 14 },
              hoverinfo: "skip",
            });
          });
        }
        delete layout.scene;
        const half = tab.model.width * 0.53;
        layout.title.text = `Top face · ${plots.surface.length.toLocaleString()} triangles`;
        layout.margin = { l: 48, r: 20, b: 48, t: 56 };
        layout.xaxis = {
          title: { text: "x (mm)" },
          range: [-half, half],
          constrain: "domain",
          showgrid: false,
          zeroline: false,
        };
        layout.yaxis = {
          title: { text: "y (mm)" },
          range: [half, -half],
          scaleanchor: "x",
          constrain: "domain",
          showgrid: false,
          zeroline: false,
        };
      }
    }
    await Plotly.react("plot", data, layout, { responsive: true, displaylogo: false, scrollZoom: true });
    if (active()) $("message").textContent = "";
  } catch (error) {
    if (active()) $("message").textContent = error.message;
  }
}
async function compute(action) {
  const tab = current;
  if (tab.busy) return;
  const before = tab.state;
  if (action === "solve") tab.controller = new AbortController();
  tab.busy = true;
  tab.state = action === "solve" ? "Solving…" : "Validating…";
  render();
  try {
    const result = await evaluate(tab, action);
    if (result.figure) {
      tab.plots = {};
      tab.plots.mesh = result.mesh.figure;
      tab.plots.stats = result.mesh.stats;
      tab.plots.surface = result.mesh.surface;
      tab.plots.solve = result.figure;
      tab.plots.flux = result.flux;
      tab.solvedModel = structuredClone(tab.model);
      tab.solvedPlots = tab.plots;
      tab.previous = null;
    }
    if (action !== "validate" || !tab.result?.power) tab.result = result;
    tab.state = !result.valid ? "Check model" : result.figure ? "Solved" : "Validated";
  } catch (error) {
    if (tab.controller?.signal.aborted || tab.result?.grid) {
      tab.state = before;
      tab.busy = false;
      tab.controller = null;
      if (tab === current) {
        render();
        notify(error.name === "AbortError" ? "Simulation cancelled" : error.message);
      }
      return;
    }
    tab.result = { report: error.message };
    tab.state = "Check model";
  }
  tab.controller = null;
  tab.busy = false;
  tab.group = "Results";
  tab.selection = null;
  tab.index = 0;
  if (!tab.result.grid && tab.plots.solve) tab.plots = {};
  tab.view = tab.result.grid ? "solve" : "system";
  if (current === tab) {
    if ($("workspace").classList.contains("focus")) $("inspectorToggle").click();
    render();
    $("inspectorScroll").scrollTop = 0;
    display(tab.view);
  }
}
$("contrast").onclick = () => {
  const tab = current;
  tab.comparison = null;
  tab.result.effect = !tab.result.effect;
  if (tab.result.effect) {
    (tab.surfaces ??= {})[tab.view] = false;
    tab.expanded = false;
  }
  render();
  display(tab.view);
};
$("fieldDisplay").onchange = () => {
  const tab = current,
    mode = $("fieldDisplay").value;
  (tab.surfaces ??= {})[tab.view] = mode === "single";
  if (tab.view === "solve") {
    const preference = mode === "single" ? "volume" : mode;
    if (tab.model.view !== preference) {
      tab.model.view = preference;
      tab.dirty = true;
      if (preference !== "volume") {
        tab.comparison = null;
        tab.result.effect = false;
      }
    }
  }
  render();
  display(tab.view);
};
$("isoValue").oninput = () => {
  const value = $("isoValue").valueAsNumber;
  current.threshold = Number.isFinite(value) ? value : null;
  (current.thresholds ??= {})[current.view] = current.threshold;
  scene.draw();
};
$("run").onclick = () => compute("solve");
$("check").onclick = () => compute("validate");
$("meshFace").onclick = () => {
  current.topMesh = true;
  display("mesh");
};
$("mesh3D").onclick = () => {
  current.topMesh = false;
  display("mesh");
};
$("iso").onclick = () => scene.reset();
$("topView").onclick = () => scene.reset("top");
$("front").onclick = () => scene.reset("front");
new ResizeObserver(() => {
  if ($("plot").data && $("plot").clientWidth) Plotly.Plots.resize($("plot"));
}).observe($("plot"));
function theme(light) {
  document.documentElement.classList.toggle("light", light);
  $("theme").innerHTML = icon(light ? "moon" : "sun");
  if (current?.group === "Studies") renderStudy();
  else if (current) {
    dashboard();
    display(current.view);
  }
}
theme(localStorage.getItem("momentrt-theme") === "light");
$("theme").onclick = () => {
  const light = !document.documentElement.classList.contains("light");
  localStorage.setItem("momentrt-theme", light ? "light" : "dark");
  theme(light);
};
$("back").onclick = () => home(true);
$("resume").onclick = () => activate(current);
document
  .querySelectorAll(".new")
  .forEach((el) => (el.onclick = () => openProject({ ...base, name: "Untitled " + (tabs.length + 1) })));
document.querySelectorAll(".open").forEach((el) => (el.onclick = () => $("file").click()));
function importText(text) {
  try {
    const { momentrt, model } = JSON.parse(text);
    if (![1, 2, 3].includes(momentrt) || !model) throw Error();
    const input = normalize(model),
      schema = normalize(base);
    if (
      Object.keys(input).length !== Object.keys(schema).length ||
      Object.entries(schema).some(([key, value]) => {
        if (types[key])
          return (
            !Array.isArray(input[key]) ||
            input[key].length > 16 ||
            (!input[key].length && key !== "spheres") ||
            input[key].some(
              (item) =>
                Object.keys(item).some((k) => !keys[key].includes(k) && !["label", "color", "opacity"].includes(k)) ||
                (item.label !== undefined && (typeof item.label !== "string" || item.label.length > 32)) ||
                (item.color !== undefined && !/^#[0-9a-f]{6}$/i.test(item.color)) ||
                (item.opacity !== undefined &&
                  !(Number.isFinite(item.opacity) && item.opacity >= 0 && item.opacity <= 1)) ||
                keys[key].some((k) => !Number.isFinite(item[k])),
            )
          );
        return (
          typeof input[key] !== typeof value ||
          (choices[key] && !choices[key].includes(input[key])) ||
          (typeof value === "number" && !Number.isFinite(input[key]))
        );
      })
    )
      throw Error();
    openProject(input);
  } catch {
    notify("Unsupported MomentRT project file");
  }
}
async function readFile(file) {
  if (!file) return;
  if (file.size > 32768) return notify("Project exceeds 32 KiB");
  importText(await file.text());
}
$("file").onchange = (event) => {
  readFile(event.target.files[0]);
  event.target.value = "";
};
document.ondragover = (event) => event.preventDefault();
document.ondrop = (event) => {
  event.preventDefault();
  readFile(event.dataTransfer.files[0]);
};
$("save").onclick = () => {
  download(
    current.model.name + ".json",
    JSON.stringify({ momentrt: 3, model: current.model }, null, 2),
    "application/json",
  );
  current.dirty = false;
  render();
};
window.onbeforeunload = (event) => {
  if (tabs.some((tab) => tab.dirty)) {
    event.preventDefault();
    event.returnValue = true;
  }
};
home(true);
// Keep the menu clear of the model when the toolbar wraps.
function positionSceneMenu() {
  const toolbar = $("sceneButton").parentElement.getBoundingClientRect();
  const menu = $("sceneMenu");
  menu.style.setProperty("--scene-top", toolbar.bottom + 4 + "px");
  menu.style.setProperty("--scene-right", Math.max(12, innerWidth - toolbar.right + 12) + "px");
}
$("sceneMenu").addEventListener("beforetoggle", (event) => {
  if (event.newState === "open") positionSceneMenu();
});
new ResizeObserver(() => {
  if ($("sceneMenu").matches(":popover-open")) positionSceneMenu();
}).observe($("sceneButton").parentElement);
$("inspectorToggle").onclick = () => {
  const focus = $("workspace").classList.toggle("focus");
  const toggle = $("inspectorToggle");
  toggle.title = focus ? "Show inspector" : "Hide inspector";
  toggle.setAttribute("aria-label", toggle.title);
  toggle.setAttribute("aria-expanded", String(!focus));
};
const grip = document.querySelector(".grip");
grip.onpointerdown = (e) => grip.setPointerCapture(e.pointerId);
grip.onpointermove = (e) => {
  if (!grip.hasPointerCapture(e.pointerId)) return;
  const width = Math.min(innerWidth * 0.4, Math.max(260, e.clientX));
  $("workspace").style.setProperty("--inspector-width", width + "px");
};
const studyDefaults = {
  solver: "P1, SP3, P3",
  step: "0.75, 0.6, 0.5",
  distance: "1.6, 2, 2.4",
  power: "0.5, 1, 2",
  baseAbsorption: "0.01, 0.02, 0.05",
  baseScattering: "0.5, 1, 2",
  sphereRadius: "0.3, 0.5, 0.7",
  sphereDepth: "1, 1.5, 2",
  sphereAbsorption: "0.05, 0.25, 0.5",
  sphereScattering: "0.5, 1, 2",
  detectorRadius: "0.3, 0.5, 0.7",
  sourceRadius: "0.3, 0.5, 0.7",
};
function sweepAxis(key, text, spacing) {
  const parts = text.split(",").map((s) => s.trim());
  if (
    parts.length > 12 ||
    parts.some((s) => !s || (key === "solver" ? !choices.solver.includes(s) : !Number.isFinite(+s) || +s < 0))
  )
    throw Error("Enter 1–12 values for each axis. Solver options are P1, SP3 and P3.");
  if (key === "solver") return parts;
  if (spacing === "List") return parts.map(Number);
  const [start, end, count] = parts.map(Number);
  if (
    parts.length !== 3 ||
    !Number.isInteger(count) ||
    count < 2 ||
    count > 12 ||
    start === end ||
    (spacing === "Log" && Math.min(start, end) <= 0)
  )
    throw Error("Enter distinct endpoints and a count of 2–12. Log endpoints must be positive.");
  return Array.from(
    { length: count },
    (_, i) =>
      +(
        spacing === "Log" ? start * (end / start) ** (i / (count - 1)) : start + ((end - start) * i) / (count - 1)
      ).toPrecision(10),
  );
}
function studyModel(model, study, row) {
  const copy = structuredClone(model);
  for (const [key, value] of [
    [study.key, row.value],
    [study.secondKey, row.second],
  ]) {
    if (!key) continue;
    if (key === "distance") {
      copy.detectors[0].x = copy.sources[0].x + Number(value);
      copy.detectors[0].y = copy.sources[0].y;
    } else if (key === "power") copy.sources[study.sources ?? 0].power = Number(value);
    else if (key.startsWith("sphere")) {
      if (!copy.spheres.length) throw Error("Add an inclusion first.");
      copy.spheres[study.spheres ?? 0][
        { sphereRadius: "radius", sphereDepth: "z", sphereAbsorption: "absorption", sphereScattering: "scattering" }[
          key
        ]
      ] = Number(value);
    } else if (key === "detectorRadius" || key === "sourceRadius") {
      const type = key === "detectorRadius" ? "detectors" : "sources";
      copy[type][study[type] ?? 0].radius = Number(value);
    } else if (Object.hasOwn(studyDefaults, key)) copy[key] = key === "solver" ? value : Number(value);
  }
  return copy;
}
function renderStudy() {
  const study = (current.study ??= {
    key: "solver",
    series: studyDefaults.solver,
    spacing: "List",
    secondKey: "",
    seriesB: "",
    spacingB: "List",
    metric: "coupling",
    mapDetector: "D1",
    rows: [],
  });
  const { key, secondKey, rows, metric, running } = study;
  $("studyTargets").replaceChildren();
  for (const [type, parameters] of Object.entries({
    sources: ["sourceRadius", "power"],
    detectors: ["detectorRadius"],
    spheres: ["sphereRadius", "sphereDepth", "sphereAbsorption", "sphereScattering"],
  })) {
    const list = current.model[type];
    const index = study[type] ?? 0;
    const prefix = type === "spheres" ? "I" : type[0].toUpperCase();
    for (const select of [$("parameter"), $("secondKey")])
      for (const option of select.options)
        if (parameters.includes(option.value))
          option.textContent = option.textContent.replace(/^[ISD]\d+ /, prefix + (index + 1) + " ");
    if (list.length < 2 || !parameters.some((k) => k === key || k === secondKey)) continue;
    const label = document.createElement("label"),
      picker = document.createElement("select");
    label.textContent = types[type];
    list.forEach((item, i) => picker.add(new Option(prefix + (i + 1) + (item.label ? " · " + item.label : ""), i)));
    picker.value = index;
    picker.disabled = !!running;
    picker.onchange = () => {
      study[type] = +picker.value;
      study.rows = [];
      study.status = "";
      renderStudy();
    };
    label.append(picker);
    $("studyTargets").append(label);
  }
  const detectors = current.model.detectors.map((_, i) => "D" + (i + 1));
  $("mapDetector").replaceChildren(...detectors.map((name) => new Option(name, name)));
  $("parameter").value = key;
  $("secondKey").value = secondKey;
  for (const id of ["series", "spacing", "seriesB", "spacingB", "mapDetector", "metric"]) $(id).value = study[id];
  for (const option of $("secondKey").options) option.disabled = option.value === key;
  $("axisB").hidden = !secondKey;
  $("spacing").parentElement.hidden = key === "solver";
  $("spacingB").parentElement.hidden = secondKey === "solver";
  $("seriesLabel").textContent = study.spacing === "List" ? "Values" : "From, to, n";
  $("labelB").textContent = study.spacingB === "List" ? "Values" : "From, to, n";
  for (const id of ["secondKey", "parameter", "series", "seriesB", "spacing", "spacingB", "startStudy"])
    $(id).disabled = !!running || !!current.busy;
  $("pauseStudy").disabled = $("stopStudy").disabled = !running || !!study.stop;
  $("pauseStudy").textContent = study.paused ? "Resume" : "Pause";
  $("studyCSV").disabled = !rows.length;
  $("playStudy").hidden = running || rows.length < 2;
  $("studySVG").hidden = $("studyPNG").hidden = !rows.length;
  $("saveSweep").disabled = !!running;
  $("progress").textContent =
    study.status || "Select a parameter to sweep. Add a second axis for a detector response map.";
  $("runs").replaceChildren();
  $("chart").hidden = !rows.length;
  if (!rows.length) {
    return;
  }
  const label = $("parameter").selectedOptions[0].textContent;
  const labelB = $("secondKey").selectedOptions[0].textContent;
  const axisTitles = secondKey ? [label, labelB] : [label];
  const table = document.createElement("table");
  const head = table.createTHead().insertRow();
  const meshSweep = key === "step" && !secondKey;
  const columns = meshSweep ? detectors.flatMap((name) => [name, "Δ " + name + " (%)"]) : detectors;
  if (meshSweep) {
    const note = document.createElement("p");
    note.textContent =
      "Δ compares each power with the preceding row. Use decreasing mesh sizes and check the contact spacing.";
    $("runs").append(note);
  }
  for (const name of [...axisTitles, ...columns, "Diagnostics", ""]) {
    const th = document.createElement("th");
    th.textContent = name;
    head.append(th);
  }
  const body = table.createTBody();
  for (const [index, row] of rows.entries()) {
    const tr = body.insertRow();
    tr.insertCell().textContent = row.value;
    if (secondKey) tr.insertCell().textContent = row.second;
    for (const name of detectors) {
      const value = row[metric][name];
      tr.insertCell().textContent = value == null ? "—" : +value.toPrecision(5) + (metric === "power" ? " µW" : "%");
      if (meshSweep) {
        const previous = rows[index - 1]?.power[name];
        const change = tr.insertCell();
        change.textContent =
          previous && row.power[name] != null
            ? +((100 * (row.power[name] - previous)) / previous).toPrecision(4) + "%"
            : "—";
      }
    }
    const details = document.createElement("details"),
      summary = document.createElement("summary"),
      pre = document.createElement("pre");
    summary.textContent = !row.valid ? "Unresolved" : row.report.includes("Warning:") ? "Warnings" : "Report";
    pre.textContent = row.report;
    details.append(summary, pre);
    tr.insertCell().append(details);
    const inspect = button(tr.insertCell(), "View 3D", () => {
      const model = studyModel(current.model, study, row);
      model.name += " · " + [row.value, row.second].filter((v) => v != null).join(" / ");
      model.view = "volume";
      openProject(model);
      compute("solve");
    });
    inspect.disabled = !row.valid;
  }
  $("runs").append(table);
  const ink = getComputedStyle(document.documentElement);
  const traces = secondKey
    ? [
        {
          type: "heatmap",
          x: study.x,
          y: study.y,
          z: study.y.map((b) =>
            study.x.map((a) => rows.find((r) => r.value === a && r.second === b)?.[metric][study.mapDetector] ?? null),
          ),
          colorscale: "Viridis",
          hoverongaps: false,
          colorbar: { title: { text: metric === "power" ? "µW" : "%" } },
        },
      ]
    : detectors.map((name) => ({
        name,
        x: rows.map((r) => r.value),
        y: rows.map((r) => r[metric][name] ?? null),
        type: key === "solver" ? "bar" : "scatter",
        mode: "lines+markers",
        marker: { size: 8 },
      }));
  Plotly.react(
    "chart",
    traces,
    {
      paper_bgcolor: "transparent",
      plot_bgcolor: "transparent",
      font: { color: ink.getPropertyValue("--ink") },
      margin: { t: 28, b: 52, l: 74, r: 18 },
      legend: { orientation: "h", y: 1.04 },
      xaxis: {
        title: { text: label },
        tickmode: secondKey ? "array" : "auto",
        tickvals: study.x,
        ticktext: study.x.map(String),
        type: study.spacing === "Log" ? "log" : key === "solver" ? "category" : "linear",
        gridcolor: ink.getPropertyValue("--line"),
      },
      yaxis: {
        title: { text: secondKey ? labelB : $("metric").selectedOptions[0].textContent },
        tickmode: secondKey ? "array" : "auto",
        tickvals: secondKey ? study.y : undefined,
        ticktext: secondKey ? study.y.map(String) : undefined,
        type: study.spacingB === "Log" && secondKey ? "log" : secondKey === "solver" ? "category" : "linear",
        gridcolor: ink.getPropertyValue("--line"),
      },
    },
    { responsive: true, displayModeBar: false },
  );
  const chart = $("chart");
  chart.removeAllListeners?.("plotly_click");
  chart.on("plotly_click", (e) => {
    const point = e.points[0];
    const index = secondKey
      ? rows.findIndex((r) => String(r.value) === String(point.x) && String(r.second) === String(point.y))
      : point.pointNumber;
    if (index >= 0) highlightRun(index);
  });
  $("studyCSV").onclick = () =>
    download(
      "study.csv",
      [
        [...axisTitles, ...detectors.flatMap((name) => [name + "_uW", name + "_coupling_percent"])].join(","),
        ...rows.map((row) =>
          [
            row.value,
            ...(secondKey ? [row.second] : []),
            ...detectors.flatMap((name) => [row.power[name], row.coupling[name]]),
          ].join(","),
        ),
      ].join("\n"),
      "text/csv",
    );
}
new ResizeObserver(() => {
  if ($("chart").data && $("chart").clientWidth) Plotly.Plots.resize($("chart"));
}).observe($("chart"));
for (const [key, title] of Object.entries({
  baseScattering: "Background μs′ (mm⁻¹)",
  sphereRadius: "I1 radius (mm)",
  sphereDepth: "I1 depth (mm)",
  sphereAbsorption: "I1 μa (mm⁻¹)",
  sphereScattering: "I1 μs′ (mm⁻¹)",
  detectorRadius: "D1 radius (mm)",
  sourceRadius: "S1 radius (mm)",
}))
  $("parameter").add(new Option(title, key));
for (const option of $("parameter").options) $("secondKey").append(option.cloneNode(true));
for (const id of ["parameter", "secondKey", "series", "seriesB", "spacing", "spacingB", "metric", "mapDetector"]) {
  $(id).oninput = () => {
    const study = current.study;
    const key = id === "parameter" ? "key" : id;
    study[key] = $(id).value;
    if (!["metric", "mapDetector"].includes(id)) {
      study.rows = [];
      study.status = "";
      if (id === "parameter" || id === "secondKey") {
        if (study.secondKey === study.key) study.secondKey = "";
        const suffix = id === "parameter" ? "" : "B";
        study["spacing" + suffix] = "List";
        study["series" + suffix] = studyDefaults[study[key]] ?? "";
      }
      if (id.startsWith("spacing")) {
        const suffix = id === "spacing" ? "" : "B";
        const values = studyDefaults[suffix ? study.secondKey : study.key].split(", ");
        study["series" + suffix] = study[id] === "List" ? values.join(", ") : [values[0], values.at(-1), 5].join(", ");
      }
    }
    renderStudy();
  };
}
$("pauseStudy").onclick = () => {
  const s = current.study;
  s.paused = !s.paused;
  if (!s.paused) s.resume?.();
  renderStudy();
};
$("stopStudy").onclick = () => {
  const s = current.study;
  s.stop = true;
  s.paused = false;
  s.resume?.();
  renderStudy();
};
$("saveSweep").onclick = () => {
  const { resume, ...study } = current.study;
  download("study.json", JSON.stringify({ momentrt: 3, model: current.model, study }), "application/json");
};
$("loadSweep").onclick = () => $("sweepFile").click();
$("sweepFile").onchange = async () => {
  const file = $("sweepFile").files[0];
  $("sweepFile").value = "";
  if (!file) return;
  try {
    if (file.size > 8000000) throw Error();
    const { study: s, model } = JSON.parse(await file.text());
    for (const type of Object.keys(types))
      if (s[type] != null && (!Number.isInteger(s[type]) || s[type] < 0 || s[type] >= model[type].length))
        throw Error();
    if (
      !Object.hasOwn(studyDefaults, s.key) ||
      (s.secondKey && (!Object.hasOwn(studyDefaults, s.secondKey) || s.secondKey === s.key)) ||
      !["power", "coupling"].includes(s.metric) ||
      !Array.isArray(s.rows) ||
      s.rows.length > 144
    )
      throw Error();
    for (const spacing of [s.spacing, s.spacingB]) if (!["Linear", "Log", "List"].includes(spacing)) throw Error();
    const x = sweepAxis(s.key, s.series, s.spacing),
      y = s.secondKey ? sweepAxis(s.secondKey, s.seriesB, s.spacingB) : [null];
    for (const row of s.rows) {
      if (!x.includes(row.value) || !y.includes(row.second) || typeof row.report !== "string") throw Error();
      for (const group of [row.power, row.coupling])
        if (!group || Object.values(group).some((v) => !Number.isFinite(v))) throw Error();
    }
    const previous = current;
    importText(JSON.stringify({ model, momentrt: 3 }));
    if (previous === current) throw Error();
    current.study = {
      ...s,
      x,
      y,
      running: false,
      paused: false,
      stop: false,
      status: "Loaded " + s.rows.length + " runs · View 3D recomputes a selected configuration.",
    };
    select("Studies");
  } catch {
    notify("Choose a valid Studio study JSON file.");
  }
};
$("startStudy").onclick = async () => {
  const tab = current,
    s = tab.study,
    baseModel = structuredClone(tab.model);
  try {
    s.x = sweepAxis(s.key, s.series, s.spacing);
    s.y = s.secondKey ? sweepAxis(s.secondKey, s.seriesB, s.spacingB) : [null];
    if (s.secondKey)
      for (const axis of [s.x, s.y])
        if (
          new Set(axis).size !== axis.length ||
          (typeof axis[0] === "number" && axis.some((v, i) => i && (v - axis[i - 1]) * (axis.at(-1) - axis[0]) <= 0))
        )
          throw Error("Use distinct, ordered values for a response map.");
    if ([s.key, s.secondKey].some((k) => k?.startsWith("sphere")) && !baseModel.spheres.length)
      throw Error("Add an inclusion first.");
    if ([s.key, s.secondKey].some((k) => k?.startsWith("base")) && baseModel.sample === "Skin")
      throw Error("Choose a custom sample to vary background coefficients.");
  } catch (error) {
    $("progress").textContent = error.message;
    return;
  }
  Object.assign(s, { running: true, paused: false, stop: false, rows: [] });
  const total = s.x.length * s.y.length;
  let elapsed = 0;
  try {
    for (const second of s.y)
      for (const value of s.x) {
        if (s.paused && !s.stop) {
          s.status = "Paused after " + s.rows.length + " runs";
          if (current === tab && tab.group === "Studies") renderStudy();
          await new Promise((resolve) => (s.resume = resolve));
        }
        if (s.stop || tab.study !== s || !tabs.includes(tab)) return;
        const model = studyModel(baseModel, s, { value, second });
        s.status =
          "Solving " +
          (s.rows.length + 1) +
          " of " +
          total +
          (s.rows.length
            ? " · About " + Math.ceil((elapsed / 1000 / s.rows.length) * (total - s.rows.length)) + " s remaining"
            : "");
        if (current === tab && tab.group === "Studies") renderStudy();
        const start = performance.now();
        let result;
        try {
          result = await evaluate({ model }, "measure");
        } catch (error) {
          result = { report: error.message };
        }
        elapsed += performance.now() - start;
        const power = result.readings ?? {},
          coupling = {};
        if (result.energy?.incoming_power > 0)
          for (const [name, reading] of Object.entries(power))
            coupling[name] = (100 * reading) / result.energy.incoming_power;
        s.rows.push({ value, second, power, coupling, valid: !!result.valid, report: result.report });
      }
  } finally {
    s.status =
      (s.stop ? "Stopped · " : "") +
      s.rows.length +
      " of " +
      total +
      " runs · Check sampling warnings. View 3D recomputes a selected run.";
    s.running = false;
    s.resume = null;
    if (current === tab && tab.study === s && tab.group === "Studies") renderStudy();
  }
};
// Resolve controls at event time because switching sections rebuilds the inspector.
const infoDescriptions = {
  addInclusion: "Add a sphere with its own position, radius and optical coefficients.",
  back: "Return to the example gallery. Your open projects stay available in the editor.",
  New: "Start a new contact experiment in a separate project tab.",
  Open: "Load a MomentRT JSON project from your computer into a new tab.",
  sceneButton: "Choose which layers, objects and mesh edges to show over the computed field.",
  save: "Download the project settings as JSON. Run the project again to regenerate its results.",
  copyTab: "Open a copy of the current setup in a new tab to try changes independently.",
  theme: "Switch the workspace between light and dark colors.",
  undo: "Reverse your last model edit with Ctrl or ⌘ and Z.",
  redo: "Reapply the last undone edit with Ctrl or ⌘, Shift and Z.",
  check: "Check geometry, contact sampling and solver settings before running the simulation.",
  run: "Solve the active model with all sources on. Results shows fields, detector coupling and diagnostics.",
  Sample: "Set the sample dimensions and optical properties. The top surface is at z = 0.",
  Sources: "Place illumination disks on the surface and set their radii, powers and shared wavelength.",
  Detectors: "Position collection apertures and set their radii. Run the model to see coupling in Results.",
  Inclusions:
    "Place spheres with different optical properties inside the sample. Later spheres take priority where they overlap.",
  Mesh: "Inspect the elements and adjust their size. Smaller elements resolve finer detail and increase solve time.",
  Solver: "Choose the transport model and boundary reflectance.",
  Results: "Inspect detector coupling, fields and diagnostics. Validate or run a simulation to unlock this tab.",
  Studies: "Sweep one parameter across several values and compare power or coupling for every detector.",
  inspectorToggle: "Collapse the left inspector for a wider view. Use the same arrow to bring it back.",
  visibility: "Toggle this object's outline in the scene. Hidden objects still participate in the simulation.",
  Duplicate: "Make an offset copy of the selected object with the same properties.",
  Delete: "Remove the selected object from the model. At least one source and one detector must remain.",
  "Optical coefficient presets": "Choose a pair of absorption and reduced scattering coefficients for this material.",
  preset:
    "Apply the selected absorption and reduced scattering values. The refractive index and phase function stay unchanged.",
  "Full diagnostics": "Read the model checks, sampling warnings and available solver diagnostics.",
  iso: "Return to the default angled 3D view and reset zoom.",
  topView: "Look down onto the sample surface to check contact positions and spacing.",
  front: "Look along the y axis to see the x–z plane. Depth increases down the screen.",
  "Top face": "Inspect the surface triangles around sources and detectors.",
  "3D edges": "Return to the three-dimensional mesh preview.",
  Fluence: "See the light arriving from all directions at each point, in W/m².",
  Flux: "Arrows show projected flow. Dots point along the viewing axis. Color shows magnitude. Use Front and a source region to follow flow into the sample.",
  Adjoint: "See how strongly a unit source at each location would contribute to the selected detector.",
  "Absorption sensitivity":
    "Positive values indicate a loss of detector power for increased absorption. Each field uses its own detected power and volume-weighted nodal averages.",
  contrast:
    "Run a reference without any inclusions on the same mesh. Blue shows a decrease and orange an increase. Click again to return to the original field.",
  centerSection:
    "Open the nearest XZ grid plane through this inclusion. The dashed circle shows its intersection with the plane.",
  resultChecks:
    "Inspect mesh sampling warnings, field resolution and solver residuals. Open the full report for convergence checks.",
  Scale: "Map field values to color. Asinh reveals weak signals and accepts signed values. Log needs positive values.",
  Coarse: "Use larger elements for a quick mesh preview. Check small features and contact sampling.",
  Medium: "Use intermediate element sizes. The preset keeps the selected refinement regions and distance.",
  Fine: "Use smaller elements for more detail. Compare detector readings across resolutions to check convergence.",
  "Display grid": "Set the interpolation spacing for results. This does not refine the finite-element mesh.",
  quality:
    "Mean ratio measures shape. A regular tetrahedron scores 1 and a degenerate one scores 0. It does not establish convergence.",
  nodeLimit:
    "Actual node count relative to the selected solver’s Studio limit. Contact refinement and fitted interfaces can add nodes.",
  density: "Adjust how many flux arrows appear in the view.",
  region: "Display flux across the sample or near a particular source.",
  Energy: "Compare injected, absorbed and escaping power and check the energy balance.",
  Depth: "Plot fluence beneath each source center as depth increases. All sources remain active.",
  "Element CSV": "Download the original tetrahedron centers, volumes and signed absorption sensitivity densities.",
  "Nodal CSV": "Download the selected detector’s adjoint values at the original mesh nodes.",
  parameter: "Choose the setting to vary. Separation places D1 along +x from S1 at the same y.",
  series: "Enter up to 12 values separated by commas. Use the units shown beside the parameter.",
  metric: "Switch between collected power and its share of total injected power without rerunning the study.",
  startStudy: "Solve a copy of the project for each value and compare the detector responses.",
  stopStudy: "Finish the current solve, then stop the sweep and keep completed runs.",
  studyCSV: "Download collected power in µW and coupling in percent for every detector and study value.",
  name: "Set the name used in the project tabs and saved copies.",
  sample: "Choose a uniform material, a two-layer sample or the three-layer skin preset at 850 nm.",
  width: "Set the length of both sides of the square sample surface, centered at x = y = 0.",
  depth: "Set the distance from the illuminated surface to the bottom of the sample.",
  index: "Set the refractive index shared by the sample materials.",
  anisotropy: "Set the mean cosine of the scattering angle. Larger positive values favor forward scattering.",
  thickness: "Set how far the upper material extends below the sample surface.",
  wavelength:
    "Set the wavelength shared by all sources. Custom optical coefficients stay fixed. The skin preset uses 850 nm.",
  power: "Set the optical power delivered into the sample by this source, in milliwatts.",
  meshType: "Choose a fitted tetrahedral mesh or a regular Cartesian grid subdivided into tetrahedra.",
  step: "Set the target element size across the sample. Reduce it to check whether detector readings stabilize.",
  refine: "Choose which contact neighborhoods receive smaller tetrahedra.",
  contactStep: "Set the target element size near the selected disks. Smaller elements can improve aperture sampling.",
  contactDistance: "Set how far local mesh refinement extends around each selected contact.",
  displayStep: "Set the spacing of the interpolated volume in mm. This changes rendering detail only.",
  solver: "Select P1 diffusion, simplified SP3 or full P3. Higher orders require more memory.",
  reflectance: "Set the fraction of diffuse light reflected back at every face. SP3 and P3 require zero.",
  fieldDisplay:
    "Switch the current field display without solving again. Fluence also offers multiple isosurfaces and three central slices.",
  x: "Move the object's center along x, measured from the middle of the sample.",
  y: "Move the object's center along y, measured from the middle of the sample.",
  z: "Set the depth of the sphere's center below the illuminated surface.",
  radius: "Set the distance from the object's center to its edge in millimeters.",
};
for (const key of ["absorption", "baseAbsorption", "layerAbsorption"])
  infoDescriptions[key] =
    "Set the absorption coefficient in inverse millimeters. Higher values remove more light per unit path length.";
for (const key of ["scattering", "baseScattering", "layerScattering"])
  infoDescriptions[key] =
    "Set the reduced scattering coefficient in inverse millimeters. Higher values randomize the direction of light over shorter distances.";

function updateInfo(target) {
  if ($("editor").hidden) return;
  const control = target?.closest?.(
    "button,input,select,label,summary,.grip,[data-info],[data-detector],.coupling,#cube,#legend,#splitter",
  );
  let title = "Info View",
    description = "Hover over a control or use Tab to learn what it does.";
  if (control) {
    const label = control.closest("label");
    const input = label?.querySelector("input,select") ?? control;
    const text = label?.firstChild.textContent.trim() || control.textContent.trim();
    const key = label?.dataset.setting || input.dataset.info || input.id || text;
    title = input.getAttribute("aria-label") || input.title || text;
    description = infoDescriptions[key];
    if (key === "resultChecks") title = "Diagnostics";
    if (key === "quality") title = "Element quality";
    if (key === "nodeLimit") title = "Node limit";
    if (key === "toggleResults") {
      description = "Hide or reopen the result charts. Drag the divider above them to resize the panel.";
    } else if (control.matches("#cube,#legend,#splitter")) {
      title = { cube: "View cube", legend: "Color limits", splitter: "Resize charts" }[control.id];
    } else if (control.closest("#tabs")) {
      title = control.title || "Project tab";
      description = control.title
        ? "Close this project tab. Studio asks before discarding unsaved edits."
        : "Switch to this open project and restore its current view.";
    } else if (control.matches(".grip")) {
      title = "Resize inspector";
      description = "Drag this divider to adjust the width of the left inspector.";
    } else if (control.closest("[data-detector]")) {
      const name = control.closest("[data-detector]").dataset.detector;
      const item = current.model.detectors[+name.slice(1) - 1];
      title = name + (item.label ? " · " + item.label : "");
      description =
        "Select this detector for the scene, adjoint and sensitivity. Bar length compares power magnitude with the strongest detector.";
    } else if (control.dataset.export) {
      title = control.title;
      description =
        "Download the original " +
        {
          solve: "nodal fluence",
          flux: "sampled flux vectors",
          adjoint: "nodal adjoint",
          banana: "element sensitivity densities",
        }[current.view] +
        ". Comparisons and display settings do not change this file.";
    } else if (control.matches(".coupling")) {
      title = "Detector coupling";
      description =
        "Each percentage is the power collected by that aperture divided by total injected power across all sources.";
    } else if (control.closest(".objects") && !control.dataset.info) {
      description = input.matches("select")
        ? current.selection === "spheres"
          ? "Select the inclusion to inspect and edit."
          : "Select the object to inspect and edit. The listed diameter is in millimeters."
        : "Add another " + current.group.toLowerCase() + " to the model and edit its properties.";
    } else if (input.matches(".clip")) {
      const axis = text.slice(-1);
      title = "Cut " + axis;
      description =
        "Move the clipping plane along " +
        axis +
        " to reveal the volume inside the sample. The computed field stays unchanged.";
    } else if (key === "meshFace" || key === "mesh3D") description = infoDescriptions[text];
    else if (input.dataset.info === "preset") {
      title = text === "Preset" ? "Optical preset" : text + " coefficients";
      if (text === "Preset")
        description = "Apply a pair of optical coefficients. Edit either value below to customize this inclusion.";
    } else if (control.closest("#dashboard") && text === "Export CSV")
      description =
        current.view === "flux"
          ? "Download sampled element positions and flux vector components."
          : "Download coordinates and fluence at the original mesh nodes.";
    else if (control.matches("summary") && control.closest("#runs"))
      description = "Expand the diagnostics for this study value to inspect the solution and any warnings.";
  }
  if (!description) {
    title = "Info View";
    description = "Hover over a control or use Tab to learn what it does.";
  }
  $("infoTitle").textContent = title;
  $("infoText").textContent = description;
}
document.addEventListener("pointerover", (event) => updateInfo(event.target));
document.addEventListener("focusin", (event) => updateInfo(event.target));
let objectClipboard;
function physicalModel(model) {
  const project = { ...model };
  for (const type of Object.keys(types))
    project[type] = model[type].map((item) => Object.fromEntries(keys[type].map((k) => [k, item[k]])));
  return project;
}
function pasteObject() {
  if (!objectClipboard || current.busy) return;
  addObject(objectClipboard.type, objectClipboard.item);
}
$("cancel").onclick = () => current.controller?.abort();
$("perspective").onclick = () => {
  scene.perspectiveEnabled = !scene.perspectiveEnabled;
  $("perspective").setAttribute("aria-pressed", scene.perspectiveEnabled);
  scene.draw();
};
function commandMenu(entries) {
  const dialog = $("paletteDialog"),
    query = $("query"),
    matches = $("matches");
  query.value = "";
  query.oninput = () => {
    matches.replaceChildren();
    for (const [name, action] of entries)
      if (name.toLowerCase().includes(query.value.toLowerCase()))
        button(matches, name, () => {
          dialog.close();
          action();
        });
  };
  dialog.onkeydown = (e) => {
    if (e.key === "Enter" && e.target === query) matches.firstChild?.click();
    if (["ArrowUp", "ArrowDown"].includes(e.key)) {
      e.preventDefault();
      const index = Array.from(matches.children).indexOf(document.activeElement);
      matches.children[index + (e.key === "ArrowUp" ? -1 : 1)]?.focus();
      if (index === 0 && e.key === "ArrowUp") query.focus();
    }
  };
  query.oninput();
  dialog.showModal();
  query.focus();
}
document.addEventListener("keydown", (event) => {
  if (
    !current ||
    $("editor").hidden ||
    document.querySelector("dialog[open]") ||
    event.target.matches("input,select,textarea")
  )
    return;
  const key = event.key.toLowerCase();
  if (event.metaKey || event.ctrlKey) {
    if (key === "enter") $("run").click();
    else if (
      key === "c" &&
      current.selection &&
      current.model[current.selection][current.index] &&
      !getSelection().toString()
    ) {
      objectClipboard = { type: current.selection, item: { ...current.model[current.selection][current.index] } };
      notify("Object copied");
    } else if (key === "v" && objectClipboard) pasteObject();
    else return;
    event.preventDefault();
  } else if (key === "escape" && current.drawLine) {
    current.drawLine = false;
    current.lineStart = null;
    dashboard();
    scene.draw();
  }
});
function highlightRun(index) {
  const rows = $("runs").querySelectorAll("tbody tr");
  rows.forEach((row, i) => row.classList.toggle("picked", i === index));
  rows[index]?.scrollIntoView({ block: "nearest" });
  const row = current.study.rows[index];
  if (!row) return;
  Plotly.relayout($("chart"), {
    shapes: current.study.secondKey
      ? []
      : [
          {
            type: "line",
            x0: row.value,
            x1: row.value,
            y0: 0,
            y1: 1,
            yref: "paper",
            line: { color: "#f5ae45", width: 2 },
          },
        ],
    annotations: [
      {
        x: row.value,
        y: row.second ?? 1,
        yref: current.study.secondKey ? "y" : "paper",
        text: "Run " + (index + 1),
        showarrow: true,
        ay: 28,
        ax: 0,
        bgcolor: "#253247",
        font: { color: "white" },
      },
    ],
  });
}
let playback;
$("playStudy").onclick = () => {
  if (playback) {
    clearInterval(playback);
    playback = null;
    $("playStudy").textContent = "Play";
    return;
  }
  const study = current.study,
    rows = study.rows;
  let index = 0;
  $("playStudy").textContent = "Stop";
  playback = setInterval(() => {
    if (current?.group !== "Studies" || current.study !== study || rows !== study.rows || index >= rows.length) {
      $("playStudy").onclick();
      return;
    }
    highlightRun(index++);
  }, 700);
};
for (const format of ["png", "svg"]) $("study" + format.toUpperCase()).onclick = () => exportPlot($("chart"), format);
function exportPlot(chart, format) {
  Plotly.downloadImage(chart, {
    format,
    filename: "MomentRT-" + (chart === $("chart") ? "Study" : current.panel),
    width: 1250,
    height: 700,
    scale: format === "png" ? 2 : 1,
  });
}
Object.assign(infoDescriptions, {
  Matrix: "Measure each source separately with all contact refinement retained. Select a detector to highlight it.",
  Section: "Explore a two-dimensional cut of the display grid. Hover to locate the point in 3D.",
  perspective: "Toggle between orthographic and perspective projection.",
  cancel: "Stop the active simulation and keep the previous solution.",
  previous: "Open the last solved model and its results in another tab without running a simulation.",
  playStudy: "Step through completed runs on the chart and highlight the matching table row.",
  "Run matrix": "Measure each source separately. Every row requires one solver run.",
  Normalize: "Divide each curve by its own largest absolute value. Negative readings retain their sign.",
  "Log Y": "Switch to a logarithmic vertical axis when every value is positive.",
  "Section index": "Move the section through the display grid. The outline follows in the 3D view.",
  "Section plane": "Select XY, XZ or YZ to inspect a cross-section.",
  Opacity: "Set the transparency of this object in the editor.",
  objectColor: "Choose the color for this object in the editor and results.",
  Expand: "Give the analysis panel the full viewport.",
  Restore: "Display the 3D view above the analysis panel.",
  "Draw line":
    "Pick two points on the Z cut. Change the cut depth between clicks to draw across depths. Escape cancels.",
  "Save material…": "Keep this absorption and reduced scattering pair in this browser at the current wavelength.",
});
$("previous").onclick = () => {
  const { model, plots, result } = current.previous;
  openProject({ ...model, name: model.name + " · previous" });
  Object.assign(current, { result, plots, solvedModel: model, solvedPlots: plots, state: "Previous solution" });
  select("Results", 0, true, "solve");
};

document.addEventListener("pointerdown", (e) => {
  for (const menu of document.querySelectorAll(".objectRow details[open]"))
    if (!menu.contains(e.target)) menu.open = false;
});
