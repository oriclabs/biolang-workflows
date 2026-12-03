#!/usr/bin/env node
// The practical bioinformatics book redraws its diagrams when the reader
// switches between a light and a dark theme. mermaid-init.js does that by
// listening on the theme buttons, and mdBook 0.5 renamed those buttons from
// `ayu` to `mdbook-theme-ayu`. The script looked up the old names, got null,
// and threw on every page. This runs it against both sets of names.
//
// Usage: node scripts/check-mermaid-init.mjs

import { readFileSync } from "node:fs";
import vm from "node:vm";
import assert from "node:assert/strict";

const source = readFileSync(new URL("../books/practical-bioinformatics/book/mermaid-init.js", import.meta.url), "utf8");
const THEMES = ["ayu", "navy", "coal", "light", "rust"];

function run(idFor, htmlClass) {
  const listening = [];
  let reloads = 0;
  const buttons = new Map(
    THEMES.filter((theme) => idFor(theme)).map((theme) => [
      idFor(theme),
      { addEventListener: (_event, handler) => listening.push({ theme, handler }) },
    ])
  );
  const context = {
    document: {
      getElementsByTagName: () => [{ classList: [htmlClass] }],
      getElementById: (id) => buttons.get(id) ?? null,
    },
    window: { location: { reload: () => { reloads += 1; } } },
    mermaid: { initialize: () => {} },
  };
  vm.runInNewContext(source, context);
  return { listening, reloads: () => reloads };
}

for (const [label, idFor] of [
  ["mdBook 0.5 button names", (theme) => `mdbook-theme-${theme}`],
  ["older mdBook button names", (theme) => theme],
]) {
  const page = run(idFor, "light");
  assert.deepEqual(page.listening.map((entry) => entry.theme).sort(), [...THEMES].sort(), `${label}: every theme button is listened to`);
  page.listening.find((entry) => entry.theme === "light").handler();
  assert.equal(page.reloads(), 0, `${label}: staying light does not reload`);
  page.listening.find((entry) => entry.theme === "navy").handler();
  assert.equal(page.reloads(), 1, `${label}: switching to a dark theme reloads to redraw the diagrams`);
}

// A page without theme buttons (print view, a future mdBook) must not throw.
run(() => null, "light");

console.log("mermaid-init: ok");
