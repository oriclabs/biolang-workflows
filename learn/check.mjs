// Checks every lesson without running it: node learn/check.mjs [--released]
// --released also refuses results that are missing, out of date or from a test build: for the published site.
import { existsSync } from "node:fs";
import { join } from "node:path";
import { REASONS, base, bundle, categories, courses, inputs, lessons, programs, read, setup } from "./lib.mjs";

const released = process.argv.includes("--released");
const LANGUAGES = ["biolang", "python", "r", "javascript", "dart", "dotnet", "go", "c"];
const LICENCES = ["CC BY 4.0", "CC BY-SA 4.0", "CC BY-SA 3.0", "CC0", "MIT", "Artistic-2.0", "Apache-2.0"];

export function problems(folder, { strict = false } = {}) {
  const wrong = [], facts = JSON.parse(read(folder, "lesson.json"));
  const must = (good, text) => { if (!good) wrong.push(text); };
  const there = (file) => { must(existsSync(join(folder, file)), `${file} is missing`); return existsSync(join(folder, file)); };
  must(facts.schema === 3, "schema is not 3");
  for (const f of ["id", "type", "title", "summary", "level", "minutes", "biolang"]) must(facts[f], `${f} is missing`);
  must(categories.includes(facts.category), `the category "${facts.category}" is not in categories.json`);
  must(facts.tags?.length >= 1 && facts.tags.length <= 5, "give it one to five tags");
  for (const f of ["title", "authors", "url", "licence", "licenceUrl", "changed"]) must(facts.source?.[f], `source.${f} is missing`);
  must(LICENCES.includes(facts.source?.licence), `the licence "${facts.source?.licence}" is not one we may adapt`);
  there("ATTRIBUTION.md");
  // Data is never kept in the repository: readers and the runner download it from its source.
  must(!existsSync(join(folder, "data")) && !existsSync(join(folder, "..", "data")), "a data folder is in the repository: give each file's source instead");
  for (const d of facts.datasets) {
    must(!d.stored, `${d.path}: "stored" is gone: data comes from its url`);
    must(/^data\/[^/]+$/.test(d.path ?? ""), `${d.path}: a dataset goes in data/<name>`);
    must(/^[0-9a-f]{64}$/.test(d.sha256 ?? ""), `${d.path}: sha256 is missing`);
    for (const f of ["title", "url", "page", "bytes"]) must(d[f], `${d.path}: ${f} is missing`);
    if (d.archive) for (const f of ["member", "sha256", "bytes"]) must(d.archive[f], `${d.path}: archive.${f} is missing`);
  }
  const ids = facts.implementations.map((p) => p.id);
  for (const id of LANGUAGES) must(ids.includes(id) || facts.missing?.[id], `no program for ${id}, and no reason in "missing"`);
  must(facts.implementations[0].id === "biolang", "the first program must be BioLang's");
  must(facts.references.length, "no reference program");
  for (const p of programs(facts)) {
    must(setup[p.id], `setup.json has nothing for ${p.id}`);
    if (!there(p.file)) continue;
    const code = read(folder, p.file);
    if (p.id !== "biolang" && ids.includes(p.id)) must(!/\b(bl_)?eval\w*\s*\(/i.test(code), `${p.file} runs BioLang code with eval: use the SDK's methods`);
    for (const title of read(folder, "lesson.md").matchAll(/^## Step: (.*)$/gm)) must(code.includes(title[1]), `${p.file} has no step "${title[1]}"`);
  }
  for (const p of facts.references) {
    must(p.made, `${p.id}: say who wrote it, in "made"`);
    for (const d of p.differences) {
      must(REASONS.includes(d.reason), `${p.id}: the reason ${d.reason} is not one of ${REASONS.join(", ")}`);
      must(typeof d.least === "number" && d.least >= 0 && d.least < 1, `${p.id}: a difference needs "least", the smallest share that may agree`);
    }
    must(!p.differences.length || facts.explained?.length, "differences without an explanation in \"explained\"");
  }
  if (there(facts.exercises.file)) must(facts.exercises.answers.length, "the exercises have no answers");
  if (facts.proof) there(facts.proof.file);
  const steps = [...read(folder, "lesson.md").matchAll(/^## Step: (.*)$/gm)].map((m) => m[1]);
  for (const f of facts.figures ?? []) {
    must(/\.(png|svg)$/.test(f.file), `${f.file}: a figure is a PNG or an SVG`);
    must(f.what, `${f.file}: say what the figure shows, in "what"`);
    if (f.numbers) must((facts.tables ?? []).some((t) => t.file === f.numbers), `${f.file}: numbers names ${f.numbers}, which is not one of the lesson's tables`);
    for (const id of Object.keys(f.notes ?? {})) must(f.references?.[id], `${f.file}: a note for ${id}, which draws no such figure`);
    must(steps.includes(f.step), `${f.file}: "${f.step}" is not a step of lesson.md`);
    for (const id of Object.keys(f.references ?? {})) must(facts.references.some((p) => p.id === id), `${f.file}: no reference ${id}`);
  }
  try { bundle(folder, facts); } catch (error) { wrong.push(error.message); }

  // Results: never from another version of the program, never a failure.
  const file = join(folder, "results.json");
  if (!existsSync(file)) { must(!strict, "no results.json: run learn/run.mjs"); return wrong; }
  const results = JSON.parse(read(file));
  for (const p of programs(facts)) {
    const run = results.runs[p.id];
    must(run?.state !== "ERROR", `${p.id} failed: ${run?.why}`);
    if (run?.state === "RAN") must(run.inputs === inputs(folder, facts, p), `the result of ${p.id} is of an older ${base(p.file)}: run learn/run.mjs again`);
    if (strict) must(run?.state === "RAN" && !run.build, `${p.id}: no result with the published packages`);
    for (const row of results.comparisons[p.id] ?? []) must(row.reason !== "UNKNOWN", `${p.id}: ${row.table} ${row.column} differs without a reason`);
  }
  for (const f of facts.figures ?? []) {
    const made = results.figures?.[f.file] ?? {};
    must(made.biolang?.file && there(made.biolang.file), `${f.file}: BioLang's figure is not kept: run learn/run.mjs again`);
    for (const p of facts.implementations.slice(1)) if (results.runs[p.id]?.state === "RAN") must(made[p.id]?.state === "SAME", `${p.id}: ${f.file} is not BioLang's figure`);
    for (const id of Object.keys(f.references ?? {})) if (results.runs[id]?.state === "RAN") must(made[id]?.file && there(made[id].file), `${id}: its ${f.references[id]} is not kept`);
  }
  must(results.exercises?.state === "MATCH", "the exercises were not checked");
  if (facts.proof) must(results.proof?.state === "PROVED", "the proof did not pass");
  return wrong;
}

if (process.argv[1] && import.meta.url.endsWith(base(process.argv[1].replaceAll("\\", "/")))) {
  let bad = 0;
  for (const [course, name] of lessons()) {
    const found = problems(join(courses, course, name), { strict: released });
    bad += found.length;
    console.log(`${found.length ? "WRONG" : "ok   "} ${course}/${name}${found.map((f) => `\n  - ${f}`).join("")}`);
  }
  process.exit(bad ? 1 : 0);
}
