#!/usr/bin/env node
/**
 * Run every day of Practical Bioinformatics and compare what it prints with
 * the day's expected/output.txt.
 *
 * Each day ships a BioLang script (beside Python and R versions) and the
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
 * Days that need the internet (their script says `# Requires: internet`) are
 * checked with `bl check` only.
 *
 * Usage: node scripts/check-practical.mjs [day-06 day-07 ...] [--timeout 300000]
 *        BIOLANG_CLI points at the bl executable (default target/debug/bl).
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

const args = process.argv.slice(2);
const timeoutIndex = args.indexOf("--timeout");
const timeout = timeoutIndex >= 0 ? Number(args[timeoutIndex + 1]) : 300_000;
const wanted = args.filter((a, i) => /^day-\d+$/.test(a) && args[i - 1] !== "--timeout");

if (!existsSync(cli)) {
  console.error(`Cannot run the days: ${cli} is not built.`);
  console.error("Run `cargo build -p bl-cli`, or set BIOLANG_CLI.");
  process.exit(1);
}

const home = mkdtempSync(path.join(os.tmpdir(), "bl-home-"));
const env = { ...process.env, BL_HOME: home, BIOLANG_GPU: "off", NO_COLOR: "1" };
// No day run here may reach a service on someone's account: an AI provider
// (which costs money), NCBI, or a notification sent by email or Telegram.
// Without these, BioLang's AI and notification builtins take their offline
// path.
for (const name of Object.keys(env)) {
  if (/(_API_KEY|_TOKEN)$|^(LLM|OPENAI|ANTHROPIC|OLLAMA|SMTP)_/i.test(name)) delete env[name];
}

function bl(cwd, ...blArgs) {
  return spawnSync(cli, blArgs, { cwd, env, encoding: "utf8", timeout, maxBuffer: 64 << 20 });
}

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

/** Warnings and errors BioLang writes to stderr; progress lines are not. */
function problems(stderr) {
  return lines(stderr).filter((l) => /^(warning|error)\b|Error:|panicked/i.test(l));
}

function mainScript(dayDir) {
  const scripts = readdirSync(path.join(dayDir, "scripts")).filter((f) => f.endsWith(".bl"));
  if (scripts.length !== 1) throw new Error(`expected one .bl script, found ${scripts.join(", ")}`);
  return path.join("scripts", scripts[0]);
}

const days = readdirSync(daysRoot)
  .filter((d) => /^day-\d+$/.test(d))
  .filter((d) => wanted.length === 0 || wanted.includes(d))
  .sort();

const failures = [];

for (const day of days) {
  const source = path.join(daysRoot, day);
  let script;
  try {
    script = mainScript(source);
  } catch (error) {
    failures.push(`${day}: ${error.message}`);
    continue;
  }
  const text = readFileSync(path.join(source, script), "utf8");

  if (/^#\s*Requires:\s*internet/im.test(text)) {
    const result = bl(source, "check", script);
    const issues = result.status === 0 ? problems(result.stderr + result.stdout) : [];
    if (result.status !== 0 || issues.length) {
      failures.push(`${day}: bl check ${script} failed\n${(result.stdout + result.stderr).trim()}`);
    } else {
      console.log(`${day}  checked (needs the internet, not run)`);
    }
    continue;
  }

  const work = mkdtempSync(path.join(os.tmpdir(), `${day}-`));
  try {
    cpSync(source, work, { recursive: true });
    if (existsSync(path.join(work, "init.bl"))) {
      const init = bl(work, "run", "init.bl");
      if (init.status !== 0) {
        failures.push(`${day}: init.bl failed\n${init.stderr.trim()}`);
        continue;
      }
    }
    const run = bl(work, "run", script);
    if (run.error) {
      failures.push(`${day}: ${run.error.message}`);
      continue;
    }
    const issues = problems(run.stderr);
    if (run.status !== 0 || issues.length) {
      failures.push(`${day}: ${script} ${run.status !== 0 ? `exited ${run.status}` : "printed warnings"}\n${issues.join("\n") || run.stderr.trim()}`);
      continue;
    }
    const expected = lines(readFileSync(path.join(source, "expected", "output.txt"), "utf8"));
    const actual = lines(run.stdout);
    const length = Math.max(expected.length, actual.length);
    let first = -1;
    for (let i = 0; i < length; i += 1) {
      if (!lineMatches(expected[i] ?? "<end of output>", actual[i] ?? "<end of output>")) {
        first = i;
        break;
      }
    }
    if (first >= 0) {
      failures.push(
        `${day}: output differs from expected/output.txt at line ${first + 1}\n` +
          `  expected: ${expected[first] ?? "<end of output>"}\n` +
          `  actual:   ${actual[first] ?? "<end of output>"}`,
      );
      continue;
    }
    console.log(`${day}  ${actual.length} lines match`);
  } finally {
    rmSync(work, { recursive: true, force: true });
  }
}

rmSync(home, { recursive: true, force: true });

if (failures.length) {
  console.error(`\n${failures.length} day(s) failed:\n`);
  for (const failure of failures) console.error(`${failure}\n`);
  process.exit(1);
}
console.log(`\nAll ${days.length} days match their expected output.`);
