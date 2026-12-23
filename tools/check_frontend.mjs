import assert from "node:assert/strict";
import { readFileSync, readdirSync } from "node:fs";
import { Script } from "node:vm";

const studio = new URL("../MomentRT/studio/", import.meta.url);
const html = readFileSync(new URL("index.html", studio), "utf8");
const files = readdirSync(studio);
const ids = [...html.matchAll(/\bid="([^"]+)"/g)].map((match) => match[1]);
assert.equal(new Set(ids).size, ids.length, "Duplicate element ID");
for (const [, asset] of html.matchAll(/(?:src|href)="\/([^"]+)"/g)) {
  // The server provides plotly.js from the installed Plotly distribution.
  assert(asset === "plotly.js" || files.includes(asset), "Missing asset " + asset);
}
for (const name of files.filter((file) => file.endsWith(".js"))) {
  assert(html.includes('src="/' + name + '"'), "Unreferenced script " + name);
  new Script(readFileSync(new URL(name, studio), "utf8"), { filename: name });
}
