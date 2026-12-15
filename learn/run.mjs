// Runs a lesson in every language, compares every table it saves, and writes results.json:
//   node learn/run.mjs courses/<course>/<lesson> [--all | language ...]
// Each program runs in a new folder with the files of the lesson's download, so the download is what is tested.
// A run that fails or cannot start never keeps an older result. Exit code 1: something failed, differs without a
// reason, or was asked for and did not run.
//
// The programs come from the PATH, or from BIOLANG_CLI, PYTHON, RSCRIPT, DART, DESEQ2_RSCRIPT and PYDESEQ2_PYTHON.
// To test packages that are not published: BIOLANG_PACKAGE_VERSION (their version), BIOLANG_BUILD (a name for them),
// BIOLANG_NPM (a .tgz), BIOLANG_NUGET (a folder), BIOLANG_DART (the sdk/dart folder), BIOLANG_GO (the
// sdk/go folder), BIOLANG_LIBRARY (for Go and Dart) and BIOLANG_C_DIR (for C).
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { arch, platform, tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { base, bundle, compareTables, inputs, judge, parseCsv, programs, read, stored } from "./lib.mjs";

const folder = resolve(process.argv[2] ?? ""), args = process.argv.slice(3), all = args.includes("--all"), only = args.filter((a) => a !== "--all");
const facts = JSON.parse(read(folder, "lesson.json"));
for (const id of only) if (!programs(facts).some((p) => p.id === id)) throw new Error(`the lesson has no program "${id}"`);
const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1", PYTHONIOENCODING: "utf8", DOTNET_CLI_TELEMETRY_OPTOUT: "1", DOTNET_NOLOGO: "1" };
const version = env.BIOLANG_PACKAGE_VERSION ?? facts.biolang;
const tool = (name, usual) => env[name] ?? usual;
const win = platform() === "win32", exe = win ? ".exe" : "";
for (const d of facts.datasets) {
  const sum = createHash("sha256").update(readFileSync(stored(folder, d))).digest("hex");
  if (sum !== d.sha256) throw new Error(`${d.path} has checksum ${sum}, not ${d.sha256}`);
}

class Missing extends Error {}
function command(work, program, ...rest) {
  // npm is a script on Windows, which needs a shell; its arguments here have no spaces.
  const ran = spawnSync(program, rest, { cwd: work, env, encoding: "utf8", timeout: 1_200_000, maxBuffer: 1 << 28, shell: win && program === "npm" });
  if (ran.error?.code === "ENOENT") throw new Missing(`${program} is not installed`);
  if (ran.error) throw ran.error;
  if (ran.status !== 0) throw new Error(`${program} ${rest.join(" ")}\n${ran.stdout}\n${ran.stderr}`.trim());
  return ran.stdout.replace(/\r\n/g, "\n").trim();
}
const need = (name, why) => { if (!env[name]) throw new Missing(`${name} is not set: ${why}`); return env[name]; };
const python = (p, pkg) => ({ run: (f) => [p, f], version: (w) => command(w, p, "-c", `import ${pkg}; print(${pkg}.__version__)`) });
const r = (p, pkg) => ({ run: (f) => [p, f], version: (w) => command(w, p, "-e", `cat(as.character(packageVersion('${pkg}')))`) });
const how = {
  biolang: { run: (f) => [tool("BIOLANG_CLI", "bl"), "run", f], version: (w) => command(w, tool("BIOLANG_CLI", "bl"), "--version").split(/\s+/).at(-1) },
  python: python(tool("PYTHON", "python"), "biolang"),
  r: r(tool("RSCRIPT", "Rscript"), "biolang"),
  javascript: {
    prepare: (w) => command(w, "npm", "install", "--no-audit", "--no-fund", ...(env.BIOLANG_NPM ? [env.BIOLANG_NPM.replaceAll("\\", "/")] : [])),
    run: (f) => ["node", f], version: (w) => JSON.parse(read(w, "node_modules", "biolang", "package.json")).version,
  },
  dart: {
    prepare: (w) => {
      if (env.BIOLANG_DART) {
        writeFileSync(join(w, "pubspec_overrides.yaml"), `dependency_overrides:\n  biolang:\n    path: ${env.BIOLANG_DART}\n`);
        const library = need("BIOLANG_LIBRARY", "the library for the Dart package under test").replaceAll("\\", "/");
        writeFileSync(join(w, "pubspec.yaml"), `${read(w, "pubspec.yaml")}hooks:\n  user_defines:\n    biolang:\n      prebuilt: ${library}\n`);
      }
      command(w, tool("DART", "dart"), "pub", "get");
    },
    run: (f) => [tool("DART", "dart"), "run", f], version: (w) => read(w, "pubspec.lock").match(/\n {2}biolang:\n(?: {4}.*\n)*? {4}version: "([^"]+)"/)?.[1],
  },
  dotnet: {
    prepare: (w) => {
      // A local build of the package, and nuget.org for what it needs: no other feed of this computer's own settings.
      if (env.BIOLANG_NUGET) writeFileSync(join(w, "NuGet.config"), `<configuration><packageSources><clear /><add key="local" value="${env.BIOLANG_NUGET}" /><add key="nuget.org" value="https://api.nuget.org/v3/index.json" /></packageSources></configuration>`);
      command(w, "dotnet", "build", "-c", "Release", "--nologo", "-v", "quiet");
    },
    run: () => ["dotnet", "run", "--no-build", "-c", "Release"], version: (w) => read(w, "obj", "project.assets.json").match(/"BioLang\/([^"]+)"/)?.[1],
  },
  go: {
    prepare: (w) => {
      need("BIOLANG_LIBRARY", "the BioLang library file");
      if (env.BIOLANG_GO) command(w, "go", "mod", "edit", `-replace=github.com/oriclabs/biolang/sdk/go=${env.BIOLANG_GO}`);
      command(w, "go", "mod", "tidy");
      command(w, "go", "build", "-o", `lesson-go${exe}`, "lesson.go");
    },
    run: (f, w) => [join(w, `lesson-go${exe}`)], version: () => version,
  },
  c: {
    prepare: (w) => {
      need("BIOLANG_C_DIR", "the unpacked C library");
      command(w, "cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", ...(env.CMAKE_ARGS ? env.CMAKE_ARGS.split(";") : []));
      command(w, "cmake", "--build", "build", "--config", "Release");
    },
    run: (f, w) => [join(w, "build", `lesson${exe}`)], version: () => version,
  },
  bioconductor: r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "DESeq2"),
  pydeseq2: python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  ggplot2: r(tool("RSCRIPT", "Rscript"), "ggplot2"),
  dplyr: r(tool("RSCRIPT", "Rscript"), "dplyr"),
  chippeakanno: r(tool("RSCRIPT", "Rscript"), "ChIPpeakAnno"),
  matplotlib: python(tool("PYTHON", "python"), "matplotlib"),
};

if (env.LEARN_TEST_STAND_IN) for (const [id, name] of [["biolang", "BIOLANG_CLI"], ["python", "PYTHON"], ["bioconductor", "RSCRIPT"]]) how[id] = { run: (f) => [env[name], "--input-type=commonjs", "-e", `require("vm").runInThisContext(require("fs").readFileSync(${JSON.stringify(f)}, "utf8"))`], version: () => "test" };

const today = new Date().toISOString().slice(0, 10), system = `${platform()} ${arch()}`;
const names = (p) => p.columnNames ?? {};
/** Runs one program in a new folder; gives its result and its tables. */
function attempt(p, extra = {}) {
  const work = mkdtempSync(join(tmpdir(), "lesson-"));
  try {
    for (const [name, content] of Object.entries({ ...bundle(folder, facts, version), ...extra })) {
      mkdirSync(dirname(join(work, name)), { recursive: true });
      writeFileSync(join(work, name), content);
    }
    how[p.id].prepare?.(work);
    const [program, ...rest] = how[p.id].run(base(p.file), work);
    const began = performance.now();
    // `dart run` writes this to the program's output each time it builds the native library.
    const output = command(work, program, ...rest).replace(/^(Running build hooks\.\.\.)+/, "");
    const seconds = Math.round((performance.now() - began) / 100) / 10;
    const tables = {}, sums = createHash("sha256");
    for (const t of facts.tables) {
      if (p.without?.includes(t.file)) continue;
      if (!existsSync(join(work, t.file))) throw new Error(`it did not write ${t.file}`);
      const text = read(work, t.file);
      sums.update(text);
      tables[t.file] = parseCsv(text, names(p));
    }
    const kept = Object.fromEntries((p.gives ?? []).map((f) => [f, read(work, f)]));
    const figures = programs(facts).includes(p) ? drawn(p, work) : {};
    return { figures, run: { state: "RAN", date: today, version: how[p.id].version(work), ...(env.BIOLANG_BUILD && facts.implementations.includes(p) && { build: env.BIOLANG_BUILD }), system, inputs: inputs(folder, facts, p), seconds, output, tables: sums.digest("hex").slice(0, 16) }, tables, kept };
  } catch (error) {
    const missing = error instanceof Missing;
    return { run: { state: missing ? "NOT_RUN" : "ERROR", date: today, why: missing ? error.message : error.message.slice(0, 2000) } };
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/**
 * The figures a program saved. A reference saves its own, named in the lesson; an SDK saves BioLang's,
 * as PNG or, where it has no PNG writer, as SVG.
 */
function drawn(p, work) {
  const found = {};
  for (const f of facts.figures ?? []) {
    const reference = facts.references.includes(p);
    const names = reference ? [f.references?.[p.id]].filter(Boolean) : [f.file, f.file.replace(/\.(png|svg)$/, (x) => (x === ".png" ? ".svg" : ".png"))];
    const name = names.find((n) => existsSync(join(work, n)));
    if (name) found[f.file] = { name, bytes: readFileSync(join(work, name)) };
    else if (!reference) throw new Error(`it did not save ${f.file}`);
  }
  return found;
}

/** An SVG drawn as PNG by bl, as save_png draws a plot. */
function rasterised(bytes) {
  const work = mkdtempSync(join(tmpdir(), "figure-"));
  try {
    writeFileSync(join(work, "in.svg"), bytes);
    writeFileSync(join(work, "draw.bl"), 'save_png(read_text("in.svg"), "out.png")\n');
    command(work, tool("BIOLANG_CLI", "bl"), "run", "draw.bl");
    return readFileSync(join(work, "out.png"));
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/**
 * An SDK's figure must be BioLang's: the same bytes, or the same picture once drawn. A package built
 * with another compiler (R's is built with GNU's on Windows) can round log and exp differently in the
 * last bit, which moves an SVG's coordinates in their 13th digit and no pixel.
 */
function sameFigure(ours, theirs) {
  if (ours.name === theirs.name && ours.bytes.equals(theirs.bytes)) return true;
  const png = (f) => (f.name.endsWith(".svg") ? rasterised(f.bytes) : f.bytes);
  return png(ours).equals(png(theirs));
}

/** Keeps a figure for the page, in the lesson's figures folder. */
function keep(name, bytes) {
  mkdirSync(join(folder, "figures"), { recursive: true });
  writeFileSync(join(folder, "figures", name), bytes);
  return `figures/${name}`;
}

/** The numbers a program prints must be those in its tables, and the rest must be what the others print. */
function printed(run, tables) {
  const wrong = [];
  for (const c of facts.checks) {
    // Without a table, what a reference prints is shown beside BioLang's, and an SDK must print BioLang's output.
    if (!c.table || !tables[c.table]) continue;
    const said = run.output.match(new RegExp(c.pattern))?.[1];
    const want = c.table ? String([...tables[c.table].rows.values()].filter((v) => v.padj !== null && v.padj < 0.05).length) : ours.run.output.match(new RegExp(c.pattern))?.[1];
    if (said !== want) wrong.push(`${c.what}: it prints ${said}, but ${c.table ? `${c.table} has` : "BioLang prints"} ${want}`);
  }
  return wrong;
}

const file = join(folder, "results.json");
const before = existsSync(file) ? JSON.parse(read(file)) : {};
const problems = [];
const say = (id, text) => console.log(`${id.padEnd(13)} ${text}`);

const ours = attempt(facts.implementations[0]);
if (ours.run.state !== "RAN") { say("biolang", `${ours.run.state} ${ours.run.why}`); process.exit(1); }
problems.push(...printed(ours.run, ours.tables).map((w) => `biolang: ${w}`));
say("biolang", `ran in ${ours.run.seconds} s`);
const results = { schema: 1, runs: { biolang: ours.run }, comparisons: {}, figures: {}, proof: null, exercises: null };
// BioLang's figures are shown for every SDK that draws the same.
for (const f of facts.figures ?? []) results.figures[f.file] = { biolang: { state: "SAVED", file: keep(f.file, ours.figures[f.file].bytes) } };

for (const p of programs(facts).slice(1)) {
  const asked = all || only.includes(p.id);
  if (only.length && !asked) {
    // Not asked for now: an earlier result stays, with its own date, while nothing it depends on has changed.
    const old = before.schema === 1 ? before.runs[p.id] : undefined;
    const good = old?.state === "RAN" && old.inputs === inputs(folder, facts, p) && before.runs.biolang?.tables === ours.run.tables;
    results.runs[p.id] = good ? old : { state: "NOT_RUN", why: old ? "The program or BioLang's results changed since" : "Not run yet" };
    if (good) {
      results.comparisons[p.id] = before.comparisons[p.id];
      if (p.gives) results.proof = before.proof;
      for (const f of facts.figures ?? []) if (before.figures?.[f.file]?.[p.id]) results.figures[f.file][p.id] = before.figures[f.file][p.id];
    }
    continue;
  }
  const theirs = attempt(p);
  results.runs[p.id] = theirs.run;
  if (theirs.run.state !== "RAN") {
    say(p.id, `${theirs.run.state} ${theirs.run.why}`);
    if (theirs.run.state === "ERROR" || asked) problems.push(`${p.id}: ${theirs.run.state}`);
    continue;
  }
  const sdk = facts.implementations.includes(p);
  for (const f of facts.figures ?? []) {
    const mine = theirs.figures[f.file];
    if (!mine) continue;
    if (!sdk) { results.figures[f.file][p.id] = { state: "SAVED", file: keep(`${p.id}-${mine.name}`, mine.bytes) }; continue; }
    const same = sameFigure(ours.figures[f.file], mine);
    results.figures[f.file][p.id] = same ? { state: "SAME", as: mine.name } : { state: "DIFFERENT", as: mine.name, file: keep(`${p.id}-${mine.name}`, mine.bytes) };
    if (!same) problems.push(`${p.id}: ${mine.name} is not BioLang's figure`);
  }
  try {
    const { rows, errors } = judge(compareTables(facts, ours.tables, theirs.tables, { exact: sdk, without: p.without }), sdk ? [] : p.differences);
    if (sdk && theirs.run.output !== ours.run.output) errors.push("it prints something else than BioLang");
    errors.push(...printed(theirs.run, theirs.tables));
    results.comparisons[p.id] = rows;
    const n = rows.filter((x) => x.state === "MATCH").length;
    say(p.id, `ran in ${theirs.run.seconds} s; ${n} of ${rows.length} comparisons match${n < rows.length ? ", the others differ" : ""}`);
    for (const x of rows) if (x.state !== "MATCH") console.log(`   ${x.table} ${x.column}: ${x.reason}, ${x.same} of ${x.rows} the same${x.worst ? `; most different ${x.worst.row}: ${x.worst.ours} and ${x.worst.theirs}` : ""}`);
    problems.push(...errors.map((e) => `${p.id}: ${e}`));
  } catch (error) {
    results.runs[p.id] = { state: "ERROR", date: today, why: error.message };
    problems.push(`${p.id}: ${error.message}`);
  }
  if (facts.proof?.with === p.id) {
    // The reason is true if BioLang gives the reference's results once the cause is taken away.
    const proof = attempt({ id: "biolang", file: facts.proof.file }, { [base(facts.proof.file)]: read(folder, facts.proof.file), ...theirs.kept });
    if (proof.run.state !== "RAN") { problems.push(`proof: ${proof.run.why}`); results.proof = { state: "ERROR" }; } else {
      const same = judge(compareTables(facts, proof.tables, theirs.tables, { without: p.without }), facts.proof.differences ?? []);
      results.proof = { state: same.errors.length ? "ERROR" : "PROVED", date: today, rows: same.rows };
      say("proof", `${same.rows.filter((x) => x.state === "MATCH").length} of ${same.rows.length} comparisons match`);
      problems.push(...same.errors.map((e) => `proof: ${e}`));
    }
  }
}

{
  const e = facts.exercises, run = attempt({ id: "biolang", file: e.file, without: facts.tables.map((t) => t.file) }, { [base(e.file)]: read(folder, e.file) }).run;
  const want = e.answers.map((a, i) => `${i + 1}. ${a}`).join("\n");
  const got = run.output ?? run.why;
  results.exercises = { state: got === want ? "MATCH" : "ERROR", date: today };
  say("exercises", got === want ? "the answers are right" : `wrong answers:\n${got}\n--- lesson.json\n${want}`);
  if (got !== want) problems.push("exercises: the answers in lesson.json are not what the program gives");
}

writeFileSync(file, JSON.stringify(results, null, 2) + "\n");
if (problems.length) console.log(`\n${problems.length} problems:\n- ${problems.join("\n- ")}`);
process.exit(problems.length ? 1 : 0);
