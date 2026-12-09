#!/usr/bin/env node
/**
 * Run every day of Practical Bioinformatics and compare what it prints with
 * the day's expected/output.txt.
 *
 * Each day ships a BioLang script, Python and R versions of it, and the
 * output a reader should see. Until this existed nothing ran them, and most
 * had stopped working: fields and builtins BioLang does not have, `print`
 * where a line was meant, outputs recorded from an older BioLang.
 *
 * A day runs in a temporary copy of its folder, so the files init.bl and the
 * script write never land in the repository: init.bl first, if there is one,
 * then the day's script. The comparison is on standard output, line by line,
 * ignoring trailing spaces and line endings. In expected/output.txt, `{{...}}`
 * matches any text within a line, for values that change from run to run
 * (`Batch complete in {{seconds}}s`). The script must also exit cleanly and
 * print no warnings.
 *
 * `--lang` picks which version of each day runs: `bl` (the default), `python`
 * (scripts/<name>.py), `r` (scripts/<name>.R) or `all`. The Python and R
 * versions are held to the same expected/output.txt as the BioLang one, so
 * the three print the same lines. init.bl still runs first for them (it
 * writes the data they read), so `bl` is needed for every language.
 *
 * Days that need the internet (their BioLang script says
 * `# Requires: internet`) are not run: the BioLang script is checked with
 * `bl check`, the Python and R ones are only parsed.
 *
 * Usage: node scripts/check-practical.mjs [day-06 day-07 ...]
 *          [--lang bl|python|r|all] [--timeout 300000]
 *        BIOLANG_CLI points at the bl executable (default target/debug/bl),
 *        PYTHON at Python 3 (default python3, python on Windows), with the
 *        packages in days/day-01/python/requirements.txt, and RSCRIPT at
 *        Rscript (default Rscript), with the packages in days/day-01/r/install.R.
 */

import { spawnSync } from "node:child_process";
import { cpSync, existsSync, mkdtempSync, readFileSync, readdirSync, rmSync } from "node:fs";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const repositoryRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const daysRoot = path.join(repositoryRoot, "books", "practical-bioinformatics", "days");
const cli = path.resolve(
  process.env.BIOLANG_CLI ??
    path.join(repositoryRoot, "target", "debug", process.platform === "win32" ? "bl.exe" : "bl"),
);
const python = process.env.PYTHON ?? (process.platform === "win32" ? "python" : "python3");
const rscript = process.env.RSCRIPT ?? "Rscript";

const args = process.argv.slice(2);
function option(name, fallback) {
  const index = args.indexOf(name);
  return index >= 0 ? args[index + 1] : fallback;
}
const timeout = Number(option("--timeout", 300_000));
const langOption = option("--lang", "bl");
const wanted = args.filter((a) => /^day-\d+$/.test(a));

const allLanguages = ["bl", "python", "r"];
const languages = langOption === "all" ? allLanguages : [langOption];
if (!languages.every((l) => allLanguages.includes(l))) {
  console.error(`--lang must be bl, python, r or all, not ${langOption}`);
  process.exit(1);
}

if (!existsSync(cli)) {
  console.error(`Cannot run the days: ${cli} is not built.`);
  console.error("Run `cargo build -p bl-cli`, or set BIOLANG_CLI.");
  process.exit(1);
}

const home = mkdtempSync(path.join(os.tmpdir(), "bl-home-"));
const env = {
  ...process.env,
  BL_HOME: home,
  BIOLANG_GPU: "off",
  NO_COLOR: "1",
  // The expected output is UTF-8; without these Python on Windows writes
  // through the console code page and fails on the first em dash.
  PYTHONIOENCODING: "utf-8",
  PYTHONUTF8: "1",
  PYTHONDONTWRITEBYTECODE: "1",
};
// No day run here may reach a service on someone's account: an AI provider
// (which costs money), NCBI, or a notification sent by email or Telegram.
// Without these, BioLang's AI and notification builtins take their offline
// path.
for (const name of Object.keys(env)) {
  if (/(_API_KEY|_TOKEN)$|^(LLM|OPENAI|ANTHROPIC|OLLAMA|SMTP)_/i.test(name)) delete env[name];
}

function run(command, cwd, commandArgs) {
  return spawnSync(command, commandArgs, { cwd, env, encoding: "utf8", timeout, maxBuffer: 64 << 20 });
}

const runners = {
  bl: {
    extension: ".bl",
    run: (cwd, script) => run(cli, cwd, ["run", script]),
    check: (cwd, script) => run(cli, cwd, ["check", script]),
    // Warnings and errors BioLang writes to stderr; progress lines are not.
    problems: (stderr) => lines(stderr).filter((l) => /^(warning|error)\b|Error:|panicked/i.test(l)),
  },
  python: {
    extension: ".py",
    run: (cwd, script) => run(python, cwd, [script]),
    check: (cwd, script) =>
      run(python, cwd, ["-c", "import ast, sys; ast.parse(open(sys.argv[1], encoding='utf-8').read())", script]),
    // Tracebacks and anything the warnings module prints (`x.py:12: FutureWarning: ...`).
    problems: (stderr) => lines(stderr).filter((l) => /^Traceback|Warning:|^\w*Error\b/.test(l)),
  },
  r: {
    extension: ".R",
    run: (cwd, script) => run(rscript, cwd, [script]),
    check: (cwd, script) => run(rscript, cwd, ["-e", "invisible(parse(file = commandArgs(TRUE)[1]))", script]),
    // Package start-up messages go to stderr too; only warnings and errors
    // count. "package 'x' was built under R version ..." is about the
    // machine's library, not the script, so it is let through.
    problems: (stderr) =>
      lines(
        stderr
          .replace(/\r\n?/g, "\n")
          .replace(/Warning messages?:\n((\d+: )?package '[^']+' was built under R version [\d.]+ *(\n|$))+/g, ""),
      ).filter((l) => /^(Warning|Error)\b/.test(l)),
  },
};

function lines(text) {
  const out = text.replace(/\r\n?/g, "\n").split("\n").map((l) => l.trimEnd());
  while (out.length && out[out.length - 1] === "") out.pop();
  return out;
}

function lineMatches(expected, actual) {
  if (!expected.includes("{{")) return expected === actual;
  const pattern = expected
    .split(/\{\{[^}]*\}\}/)
    .map((part) => part.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"))
    .join(".*");
  return new RegExp(`^${pattern}$`).test(actual);
}

/** The day's script for one language, named like its single .bl script. */
function dayScript(dayDir, lang) {
  const scripts = readdirSync(path.join(dayDir, "scripts")).filter((f) => f.endsWith(".bl"));
  if (scripts.length !== 1) throw new Error(`expected one .bl script, found ${scripts.join(", ")}`);
  const script = path.join("scripts", scripts[0].replace(/\.bl$/, runners[lang].extension));
  if (!existsSync(path.join(dayDir, script))) throw new Error(`${script} is missing`);
  return script;
}

/** Runs one language's version of a day; returns its summary or throws. */
function checkDay(day, lang) {
  const source = path.join(daysRoot, day);
  const runner = runners[lang];
  const script = dayScript(source, lang);
  const blScript = dayScript(source, "bl");

  if (/^#\s*Requires:\s*internet/im.test(readFileSync(path.join(source, blScript), "utf8"))) {
    const result = runner.check(source, script);
    const issues = result.status === 0 ? runner.problems(result.stderr + result.stdout) : [];
    if (result.error || result.status !== 0 || issues.length) {
      throw new Error(`checking ${script} failed\n${result.error?.message ?? (result.stdout + result.stderr).trim()}`);
    }
    return { status: "skipped", note: `${lang === "bl" ? "checked" : "parsed"} (needs the internet, not run)` };
  }

  const work = mkdtempSync(path.join(os.tmpdir(), `${day}-`));
  try {
    cpSync(source, work, { recursive: true });
    if (existsSync(path.join(work, "init.bl"))) {
      const init = run(cli, work, ["run", "init.bl"]);
      if (init.status !== 0) throw new Error(`init.bl failed\n${init.stderr.trim()}`);
    }
    const result = runner.run(work, script);
    if (result.error) throw new Error(`${script}: ${result.error.message}`);
    const issues = runner.problems(result.stderr);
    if (result.status !== 0 || issues.length) {
      const detail = result.status !== 0 ? result.stderr.trim().split("\n").slice(-15).join("\n") : issues.join("\n");
      throw new Error(`${script} ${result.status !== 0 ? `exited ${result.status}` : "printed warnings"}\n${detail}`);
    }
    const expected = lines(readFileSync(path.join(source, "expected", "output.txt"), "utf8"));
    const actual = lines(result.stdout);
    const length = Math.max(expected.length, actual.length);
    for (let i = 0; i < length; i += 1) {
      if (!lineMatches(expected[i] ?? "<end of output>", actual[i] ?? "<end of output>")) {
        throw new Error(
          `${script}: output differs from expected/output.txt at line ${i + 1}\n` +
            `  expected: ${expected[i] ?? "<end of output>"}\n` +
            `  actual:   ${actual[i] ?? "<end of output>"}`,
        );
      }
    }
    return { status: "pass", note: `${actual.length} lines match` };
  } finally {
    rmSync(work, { recursive: true, force: true });
  }
}

const days = readdirSync(daysRoot)
  .filter((d) => /^day-\d+$/.test(d))
  .filter((d) => wanted.length === 0 || wanted.includes(d))
  .sort();

const failures = [];
const table = [];

for (const day of days) {
  const row = { day };
  for (const lang of languages) {
    const tag = languages.length > 1 ? `${lang.padEnd(6)}  ` : "";
    try {
      const { status, note } = checkDay(day, lang);
      row[lang] = status;
      console.log(`${day}  ${tag}${note}`);
    } catch (error) {
      row[lang] = "FAIL";
      failures.push(`${day} ${lang}: ${error.message}`);
      console.log(`${day}  ${tag}FAILED`);
    }
  }
  table.push(row);
}

rmSync(home, { recursive: true, force: true });

if (languages.length > 1) {
  console.log(`\n${["day   ", ...languages.map((l) => l.padEnd(7))].join("  ")}`);
  for (const row of table) console.log([row.day, ...languages.map((l) => row[l].padEnd(7))].join("  "));
}

if (failures.length) {
  console.error(`\n${failures.length} check(s) failed:\n`);
  for (const failure of failures) console.error(`${failure}\n`);
  process.exit(1);
}
console.log(`\nAll ${days.length} days match their expected output (${languages.join(", ")}).`);
