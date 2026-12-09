#!/usr/bin/env node
/**
 * Publish each Practical Bioinformatics day's input data beside its page.
 *
 * A day's scripts read data/... files that its init.bl writes. Someone
 * reading the book in a browser cannot run init.bl, so the book's Run buttons
 * ended in "404 File not found". This runs every day's init.bl in a temporary
 * copy of the day (as check-practical.mjs does) and copies the data/ files it
 * writes to book/src/day-NN/data/. mdBook copies those to html/day-NN/data/,
 * which is where the book runner looks for a page's data/ paths.
 *
 * Files over 1 MB are left out (day 21 writes a 34 MB FASTQ to show
 * streaming); the runner marks blocks that read them as needing your files.
 *
 * Usage:
 *   BIOLANG_CLI=<bl> node scripts/publish-practical-data.mjs           write
 *   BIOLANG_CLI=<bl> node scripts/publish-practical-data.mjs --check   compare
 *
 * --check writes nothing and exits 1 when the published files differ from
 * what init.bl writes now, so an edit to an init.bl cannot leave the book
 * serving old data. init.bl output is deterministic (checked by running every
 * day twice), which is what makes publishing it safe.
 */
import { spawnSync } from "node:child_process";
import {
  cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, statSync, writeFileSync,
} from "node:fs";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const repositoryRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const book = path.join(repositoryRoot, "books", "practical-bioinformatics");
const daysRoot = path.join(book, "days");
const pagesRoot = path.join(book, "book", "src");
const cli = path.resolve(
  process.env.BIOLANG_CLI ??
    path.join(repositoryRoot, "target", "debug", process.platform === "win32" ? "bl.exe" : "bl"),
);
const check = process.argv.includes("--check");
const LIMIT = 1 << 20;

if (!existsSync(cli)) {
  console.error(`Cannot run init.bl: ${cli} is not built. Set BIOLANG_CLI.`);
  process.exit(1);
}

const home = mkdtempSync(path.join(os.tmpdir(), "bl-home-"));
const env = { ...process.env, BL_HOME: home, BIOLANG_GPU: "off", NO_COLOR: "1" };
for (const name of Object.keys(env)) {
  if (/(_API_KEY|_TOKEN)$|^(LLM|OPENAI|ANTHROPIC|OLLAMA|SMTP)_/i.test(name)) delete env[name];
}

function filesUnder(dir, base = dir) {
  if (!existsSync(dir)) return [];
  return readdirSync(dir, { withFileTypes: true }).flatMap((entry) => {
    const full = path.join(dir, entry.name);
    return entry.isDirectory() ? filesUnder(full, base) : [path.relative(base, full).replace(/\\/g, "/")];
  });
}

// Compared as text with line endings normalised: a Windows checkout may have
// turned LF into CRLF.
const text = (file) => readFileSync(file).toString("latin1").replace(/\r\n/g, "\n");

const problems = [];
let written = 0;
for (const day of readdirSync(daysRoot).filter((d) => /^day-\d+$/.test(d)).sort()) {
  const dayDir = path.join(daysRoot, day);
  const target = path.join(pagesRoot, day, "data");
  if (!existsSync(path.join(dayDir, "init.bl"))) continue;
  const work = mkdtempSync(path.join(os.tmpdir(), `${day}-data-`));
  try {
    cpSync(dayDir, work, { recursive: true });
    const init = spawnSync(cli, ["run", "init.bl"], { cwd: work, env, encoding: "utf8", timeout: 600_000 });
    if (init.status !== 0) {
      problems.push(`${day}: init.bl failed\n${(init.stderr || "").trim()}`);
      continue;
    }
    const made = filesUnder(path.join(work, "data"))
      .filter((name) => statSync(path.join(work, "data", name)).size <= LIMIT)
      .sort();
    const published = filesUnder(target).sort();
    if (check) {
      const missing = made.filter((name) => !published.includes(name));
      const extra = published.filter((name) => !made.includes(name));
      const changed = made.filter((name) => published.includes(name)
        && text(path.join(work, "data", name)) !== text(path.join(target, name)));
      for (const name of missing) problems.push(`${day}: data/${name} is not published`);
      for (const name of extra) problems.push(`${day}: data/${name} is published but init.bl no longer writes it`);
      for (const name of changed) problems.push(`${day}: data/${name} differs from what init.bl writes`);
      continue;
    }
    rmSync(target, { recursive: true, force: true });
    for (const name of made) {
      const to = path.join(target, name);
      mkdirSync(path.dirname(to), { recursive: true });
      writeFileSync(to, readFileSync(path.join(work, "data", name)));
      written += 1;
    }
  } finally {
    rmSync(work, { recursive: true, force: true });
  }
}
rmSync(home, { recursive: true, force: true });

if (problems.length) {
  console.error(problems.join("\n"));
  if (check) console.error("\nRun `node scripts/publish-practical-data.mjs` to publish the current data.");
  process.exit(1);
}
console.log(check ? "Published day data matches init.bl." : `Published ${written} data files.`);
