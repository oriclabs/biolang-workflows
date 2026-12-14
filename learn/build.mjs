// Writes the Learn pages: node learn/build.mjs <output folder>
// Code and results come from the tested files, never from the page text.
import { existsSync, mkdirSync, readFileSync, readdirSync, writeFileSync, copyFileSync, cpSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const out = process.argv[2] ?? join(here, "out");
const courses = join(here, "..", "courses");
const setup = JSON.parse(readFileSync(join(here, "setup.json"), "utf8"));
const html = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
const inline = (s) => html(s)
  .replace(/`([^`]+)`/g, "<code>$1</code>").replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
const read = (...p) => readFileSync(join(...p), "utf8").replace(/\r\n/g, "\n");

/** The small part of Markdown the lessons use. */
function markdown(text) {
  return text.trim().split(/\n{2,}/).map((block) => {
    const lines = block.split("\n");
    if (lines[0].startsWith("|")) {
      const cells = (l) => l.trim().replace(/^\||\|$/g, "").split("|").map((c) => c.trim());
      return `<div class="scroll"><table><tr>${cells(lines[0]).map((c) => `<th>${inline(c)}</th>`).join("")}</tr>`
        + lines.slice(2).map((l) => `<tr>${cells(l).map((c) => `<td>${inline(c)}</td>`).join("")}</tr>`).join("") + "</table></div>";
    }
    const list = /^(- |\d+\. )/;
    if (list.test(lines[0])) {
      const items = [];
      for (const l of lines) list.test(l) ? items.push(l.replace(list, "")) : items.push(`${items.pop()} ${l.trim()}`);
      const tag = lines[0].startsWith("- ") ? "ul" : "ol";
      return `<${tag}>${items.map((i) => `<li>${inline(i)}</li>`).join("")}</${tag}>`;
    }
    return `<p>${inline(lines.join(" "))}</p>`;
  }).join("\n");
}

/** Cuts a program at its step comments: "" is the part before the first step. */
function steps(code, titles) {
  const parts = { "": [] };
  let now = "";
  for (const line of code.trimEnd().split("\n")) {
    const said = line.replace(/^\s*(#+|\/\/|\/\*)\s*/, "").replace(/\s*\*\/\s*$/, "").trim();
    if (titles.includes(said)) parts[now = said] = [];
    else parts[now].push(line);
  }
  for (const title of titles) if (!parts[title]) throw new Error(`no step "${title}"`);
  return Object.fromEntries(Object.entries(parts).map(([k, v]) => [k, v.join("\n").replace(/^\n+|\s+$/g, "")]));
}

/** Comments and strings in their own colour. */
const coloured = (code, language) => {
  const comment = { c: "\\/\\*[^]*?\\*\\/|\\/\\/[^\\n]*" }[/^(javascript|dart|csharp|go|c)$/.test(language) ? "c" : ""] ?? "#[^\\n]*";
  const parts = new RegExp(`("""[^]*?"""|"(?:\\\\.|[^"\\\\\\n])*"|'(?:\\\\.|[^'\\\\\\n])*'|\`[^\`]*\`)|(${comment})`, "g");
  let done = 0, text = "";
  for (const m of code.matchAll(parts)) {
    text += html(code.slice(done, m.index)) + `<span class="${m[1] ? "s" : "c"}">${html(m[0])}</span>`;
    done = m.index + m[0].length;
  }
  return text + html(code.slice(done));
};
const slug = (t) => t.replace(/<[^>]+>/g, "").toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "");

const page = (title, description, body) => `<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>${html(title)}</title><meta name="description" content="${html(description)}"><link rel="icon" href="ROOT/favicon.svg">
<script src="ROOT/design/theme.js"></script>
<link rel="stylesheet" href="ROOT/design/tokens.css"><link rel="stylesheet" href="ROOT/design/base.css"><link rel="stylesheet" href="ROOT/learn.css"></head>
<body><header class="top"><nav><a class="brand" href="ROOT/index.html"><img src="ROOT/favicon.svg" alt="" width="26" height="26">BioLang Learn</a>
<a href="https://www.biolang.dev/docs/">Docs</a><a class="far" href="https://www.biolang.dev">biolang.dev</a><button id="theme" type="button" hidden>Dark</button></nav></header>
${body}
<script src="ROOT/learn.js"></script></body></html>
`;
const write = (path, text) => {
  const root = path.split("/").slice(1).map(() => "..").join("/") || ".";
  mkdirSync(dirname(join(out, path)), { recursive: true });
  writeFileSync(join(out, path), text.replaceAll('="ROOT/', `="${root}/`));
};

function lesson(course, name) {
  const folder = join(courses, course, name);
  const facts = JSON.parse(read(folder, "lesson.json"));
  const [, ...sections] = `\n${read(folder, "lesson.md")}`.split(/\n## /);
  const intro = read(folder, "lesson.md").split("\n## ")[0].replace(/^# .*\n/, "");
  const titles = sections.map((s) => s.split("\n")[0]).filter((t) => t.startsWith("Step: ")).map((t) => t.slice(6));
  const all = [...facts.implementations, ...facts.originals];
  for (const i of all) { i.code = read(folder, i.file); i.steps = steps(i.code, titles); }
  const results = existsSync(join(folder, "results.json")) ? JSON.parse(read(folder, "results.json")) : { runs: {} };
  const code = (title) => `<div class="code">${all.map((i) => `<section data-code="${i.id}"><h4>${html(i.name)}</h4><pre><code>${
    title === null ? coloured(i.code, i.id) : i.steps[title] ? coloured(i.steps[title], i.id) : "Not available in this tool"}</code></pre></section>`).join("")}</div>`;
  const body = [];
  for (const section of sections) {
    const title = section.split("\n")[0], text = section.slice(title.length);
    if (title === "Data") {
      body.push(`<h2 id="setup">Setup</h2>` + `<div class="code">${all.map((i) => {
        const s = setup[i.id], v = (t) => html(t.replaceAll("{version}", facts.biolang));
        return `<section data-code="${i.id}"><h4>${html(i.name)}</h4><p>${html(s.needs)}.${i.note ? ` ${html(i.note)}` : ""}</p><pre><code>${v(s.install)}</code></pre>`
          + (s.check ? `<p>Check it: <code>${v(s.check)}</code></p>` : "") + `<p>Run the lesson: <code>${html(i.run)}</code></p></section>`;
      }).join("")}</div>`);
      const d = facts.datasets[0];
      body.push(`<h2 id="data">Data</h2>${markdown(text)}<p><a href="${d.url}">${html(d.title)}</a>, ${Math.round(d.bytes / 1024)} KB, from <a href="${d.page}">its own page</a>. Put it in a folder named <code>data</code>.</p>`);
      body.push(`<h3>Read the data</h3>${code("")}`);
    } else if (title.startsWith("Step: ")) {
      const t = title.slice(6);
      body.push(`<h2>${html(t.replace(/\.$/, ""))}</h2>${markdown(text)}${code(t)}`);
      if (t === titles.at(-1)) body.push(`<h2 id="result">What you should see</h2><pre><code>${html(results.runs.biolang?.output ?? "")}</code></pre>`);
    } else if (title === "Exercises") {
      const e = facts.exercises;
      body.push(`<h2>Exercises</h2>${markdown(text)}<details><summary>Answers</summary><ol>${e.answers.map((a) => `<li>${html(a)}</li>`).join("")}</ol><pre><code>${html(read(folder, e.file).trimEnd())}</code></pre></details>`);
    } else body.push(`<h2>${html(title)}</h2>${markdown(text)}`);
  }
  const n = facts.names;
  body.push(`<h2>The same thing in other tools</h2><div class="scroll"><table><tr><th>What</th><th>BioLang</th><th>DESeq2</th><th>PyDESeq2</th></tr>${
    n.map(([a, ...r]) => `<tr><td>${html(a)}</td>${r.map((c) => `<td>${/[(=]/.test(c) ? `<code>${html(c)}</code>` : html(c)}</td>`).join("")}</tr>`).join("")}</table></div>`);
  body.push(`<h2 id="comparison">Comparison</h2>${comparison(facts, results)}<h3>Why they differ</h3><ul>${facts.differences.map((d) => `<li>${html(d)}</li>`).join("")}</ul>`);
  body.push(`<h2 id="script">The whole script</h2>${code(null)}`);
  const s = facts.source;
  body.push(`<h2>Source</h2><p>Follows <a href="${s.url}">${html(s.title)}</a> by the ${html(s.authors)}, <a href="${s.licenceUrl}">${html(s.licence)}</a>, <a href="https://doi.org/${s.doi}">doi:${s.doi}</a>. ${html(s.changed)}</p>`);
  const choose = `<label class="choose">Show code in <select id="language">${facts.implementations.map((i) => `<option value="${i.id}">${html(i.name)}</option>`).join("")}<optgroup label="Original tools">${
    facts.originals.map((i) => `<option value="${i.id}">${html(i.name)} (${html(i.tool)})</option>`).join("")}</optgroup></select></label>
<label class="choose">beside <select id="beside"><option value="">nothing</option>${all.map((i) => `<option value="${i.id}">${html(i.name)}</option>`).join("")}</select></label>`;
  let contents = "";
  const text = body.join("\n").replace(/<h2(?: id="([^"]+)")?>(.*?)<\/h2>/g, (_, id, title) => {
    id ??= slug(title);
    contents += `<li><a href="#${id}">${title}</a></li>`;
    return `<h2 id="${id}">${title}</h2>`;
  });
  write(`${course}/${name}/index.html`, page(`${facts.title} - BioLang Learn`, facts.summary,
    `<main class="lesson"><details class="toc" open><summary>On this page</summary><ul>${contents}</ul></details><article><h1>${html(facts.title)}</h1><p class="meta"><a href="ROOT/index.html?category=${encodeURIComponent(facts.category)}">${html(facts.category)}</a>, ${html(facts.level.toLowerCase())}, about ${facts.minutes} minutes. You need to know: ${facts.needs.map((x) => x[0].toLowerCase() + x.slice(1)).map(html).join("; ")}.</p>
<p class="tags">Tags: ${facts.tags.map((t) => `<a href="ROOT/index.html?q=${encodeURIComponent(t)}">${html(t)}</a>`).join(", ")}</p>
${markdown(intro)}<div class="bar">${choose}</div>${text}</article></main>`));
  return { ...facts, path: `${course}/${name}/index.html` };
}

/** One row for each result; the SDKs share a column while they agree. */
function comparison(facts, { runs, date }) {
  const value = (id, check) => runs[id]?.output?.match(new RegExp(check.pattern))?.[1];
  const show = (v) => (v === undefined ? "Not available" : Number(v).toLocaleString("en-US"));
  const sdks = facts.implementations.filter((i) => i.id !== "biolang");
  const ran = sdks.filter((i) => runs[i.id]);
  const same = ran.every((i) => facts.checks.every((c) => value(i.id, c) === value("biolang", c)));
  const seconds = (id) => (runs[id] ? `${runs[id].seconds.toFixed(1)} s` : "Not run yet");
  const tools = [...facts.originals.map((o) => [o.id, o.tool]), ["biolang", same && ran.length === sdks.length ? "BioLang and all SDKs" : "BioLang"]];
  const table = `<div class="scroll"><table><tr><th>Result</th>${tools.map(([, t]) => `<th>${html(t)}</th>`).join("")}</tr>${
    facts.checks.map((c) => `<tr><td>${html(c.what)}</td>${tools.map(([id]) => `<td>${show(value(id, c))}</td>`).join("")}</tr>`).join("")
  }<tr><td>Time</td>${tools.map(([id]) => `<td>${seconds(id)}</td>`).join("")}</tr></table></div>`;
  const each = `<details><summary>Each SDK</summary><div class="scroll"><table><tr><th>Result</th>${sdks.map((i) => `<th>${html(i.name)}</th>`).join("")}</tr>${
    facts.checks.map((c) => `<tr><td>${html(c.what)}</td>${sdks.map((i) => `<td>${runs[i.id] ? show(value(i.id, c)) : "Not run yet"}</td>`).join("")}</tr>`).join("")
  }<tr><td>Time</td>${sdks.map((i) => `<td>${seconds(i.id)}</td>`).join("")}</tr></table></div></details>`;
  return `${table}${each}<p>Biopython: no step of this lesson.${date ? ` Measured ${html(date)}.` : ""}</p>`;
}

const categories = JSON.parse(read(here, "categories.json"));
/** One category from the list, and at most five tags: more would only be noise. */
function sorted(l) {
  if (!categories.includes(l.category)) throw new Error(`${l.title}: the category "${l.category}" is not in categories.json`);
  if (!l.tags?.length || l.tags.length > 5) throw new Error(`${l.title}: give it one to five tags`);
  return l;
}

const made = [];
for (const course of readdirSync(courses)) {
  if (!existsSync(join(courses, course, "course.json"))) continue;
  const c = { ...JSON.parse(read(courses, course, "course.json")), lessons: [] };
  for (const name of readdirSync(join(courses, course)).sort()) if (existsSync(join(courses, course, name, "lesson.json"))) c.lessons.push(lesson(course, name));
  made.push(c);
}
const row = (l, kind) => `<li data-category="${html(sorted(l).category)}" data-words="${html([l.title, l.summary, l.category, ...l.tags, ...(l.originals ?? []).map((o) => o.tool), ...(l.names ?? []).flat(), ...(l.words ?? [])].join(" ").toLowerCase())}"><a href="${l.path}"><b>${html(l.title)}</b><span>${html(l.category)}</span><span>${kind}</span><span>${html(l.level)}</span><span>${l.time ?? `${l.minutes} min`}</span><i>${html(l.summary)}</i></a></li>`;
const listed = JSON.parse(read(here, "listed.json"));
write("index.html", page("Learn bioinformatics - BioLang Learn", "Real analyses in BioLang, Python, R and five more languages, checked against the original tools.", `<main><h1>Learn bioinformatics</h1>
<p class="lead">Real analyses in BioLang, Python, R and five more languages, checked against the original tools.</p>
<p class="search"><label for="search">Search lessons</label><input id="search" type="search" placeholder="Topic, function or tool, such as DESeq2"></p>
<p class="filter" id="categories" role="group" aria-label="Category" hidden><button type="button" data-filter="" aria-pressed="true">All</button>${
  categories.map((c) => [c, [...made.flatMap((m) => m.lessons), ...listed].filter((l) => l.category === c).length]).filter(([, n]) => n)
    .map(([c, n]) => `<button type="button" data-filter="${html(c)}" aria-pressed="false">${html(c)} (${n})</button>`).join("")}</p>
<p>New here? <a href="https://www.biolang.dev/docs/tutorials/hello-genomics.html">Start with a first analysis</a>.</p>
<section><h2>Courses</h2>${made.map((c) => `<section><h3>${html(c.title)}</h3><p>${html(c.summary)}</p><ol class="list">${c.lessons.map((l) => row(l, "Lesson")).join("")}</ol></section>`).join("")}</section>
<section><h2>Tutorials, books and practice</h2><ul class="list">${listed.map((l) => row(l, l.type)).join("")}</ul></section>
<p id="none" hidden>Nothing found. Try another word, or look in the <a href="https://www.biolang.dev/docs/">documentation</a>.</p></main>`));
cpSync(join(here, "design"), join(out, "design"), { recursive: true });
for (const f of ["learn.css", "learn.js", "favicon.svg"]) copyFileSync(join(here, f), join(out, f));
console.log(`${made.flatMap((c) => c.lessons).length} lessons, ${listed.length} other entries in ${out}`);
