// Runs a lesson in every language and writes results.json:
//   node learn/run.mjs courses/<course>/<lesson> [language ...]
// The programs come from the PATH, or from BIOLANG_CLI, PYTHON, RSCRIPT, PYDESEQ2_PYTHON and so on. A language
// whose tools are missing is left out and named; one that fails, or an SDK that differs from BioLang, is an error.
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";

const folder = resolve(process.argv[2]), only = process.argv.slice(3);
const facts = JSON.parse(readFileSync(join(folder, "lesson.json"), "utf8"));
const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1", PYTHONIOENCODING: "utf8" };
for (const d of facts.datasets) {
  const sum = createHash("sha256").update(readFileSync(join(folder, d.path))).digest("hex");
  if (sum !== d.sha256) throw new Error(`${d.path} has checksum ${sum}, not ${d.sha256}`);
}
const tool = (name, usual) => process.env[name] ?? usual;
// What to run in a folder of its own that holds data/ and the program. `project` is a prepared folder for the
// languages that need one (node_modules, a pubspec, a go.mod, a .csproj), from PROJECT_<LANGUAGE>.
const how = {
  biolang: (f) => [tool("BIOLANG_CLI", "bl"), "run", f],
  python: (f) => [tool("PYTHON", "python"), f],
  r: (f) => [tool("RSCRIPT", "Rscript"), f],
  javascript: (f) => ["node", f],
  dart: (f) => [tool("DART", "dart"), "run", f],
  dotnet: () => ["dotnet", "run", "-c", "Release"],
  go: (f) => ["go", "run", f],
  c: () => [join(process.env.PROJECT_C ?? ".", process.platform === "win32" ? "lesson.exe" : "lesson")],
  bioconductor: (f) => [tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), f],
  pydeseq2: (f) => [tool("PYDESEQ2_PYTHON", "python"), f],
};
const file = join(folder, "results.json");
const results = existsSync(file) ? JSON.parse(readFileSync(file, "utf8")) : { runs: {} };
let failed = false;
for (const i of [...facts.implementations, ...facts.originals]) {
  if (only.length && !only.includes(i.id)) continue;
  const project = process.env[`PROJECT_${i.id.toUpperCase()}`];
  const work = project ?? mkdtempSync(join(tmpdir(), "lesson-"));
  mkdirSync(join(work, "data"), { recursive: true });
  for (const d of facts.datasets) cpSync(join(folder, d.path), join(work, d.path));
  const name = i.file.split("/").at(-1);
  cpSync(join(folder, i.file), join(work, name));
  const [program, ...rest] = how[i.id](name);
  const began = performance.now();
  const ran = spawnSync(program, rest, { cwd: work, env, encoding: "utf8", timeout: 900_000 });
  const seconds = (performance.now() - began) / 1000;
  if (!project) rmSync(work, { recursive: true, force: true });
  if (ran.error?.code === "ENOENT") { console.log(`not run   ${i.id}: ${program} is not installed`); continue; }
  if (ran.status !== 0) { failed = true; console.log(`FAILED    ${i.id}\n${ran.stdout}\n${ran.stderr}`); continue; }
  const output = ran.stdout.replace(/\r\n/g, "\n").trim();
  results.runs[i.id] = { output, seconds: Math.round(seconds * 10) / 10 };
  console.log(`ran       ${i.id} in ${seconds.toFixed(1)} s`);
}
const want = results.runs.biolang?.output;
for (const i of facts.implementations) {
  const got = results.runs[i.id]?.output;
  if (got !== undefined && got !== want) { failed = true; console.log(`DIFFERENT ${i.id}\n${got}\n--- BioLang\n${want}`); }
}
results.date = new Date().toISOString().slice(0, 10);
writeFileSync(file, JSON.stringify(results, null, 2) + "\n");
process.exit(failed ? 1 : 0);
