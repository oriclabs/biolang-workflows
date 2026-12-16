// Writes the Learn pages: node learn/build.mjs <output folder>
// Code and results come from the tested files, never from the page text.
import { existsSync, mkdirSync, readdirSync, writeFileSync, copyFileSync, cpSync } from "node:fs";
import { dirname, join } from "node:path";
import { base, bundle, categories, courses, here, inputs, listed as hasList, platforms, programs, read, setup, zip } from "./lib.mjs";

const out = process.argv[2] ?? join(here, "out");
const html = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
const inline = (s) => html(s)
  .replace(/`([^`]+)`/g, "<code>$1</code>").replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");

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

/** Where a lesson is in its course: the course, and the lessons before and after it. */
function place(course, title, names, at) {
  const next = (i) => names[i] && `<a href="../${names[i].name}/index.html">${html(names[i].title)}</a>`;
  return {
    // Above the title: the course and its lessons in order, this one marked.
    top: `<nav class="course" aria-label="The course this lesson is part of"><p>Lesson ${at + 1} of ${names.length} in the course <a href="../index.html">${html(title)}</a></p><ol>${names.map((n, i) => i === at
      ? `<li aria-current="page"><span>${html(n.title)}</span></li>` : `<li><a href="../${n.name}/index.html">${html(n.title)}</a></li>`).join("")}</ol></nav>`,
    end: `<nav class="pager" aria-label="Lessons of the course">${at > 0 ? `<p>Before: ${next(at - 1)}</p>` : ""}${at + 1 < names.length ? `<p>Next: ${next(at + 1)}</p>` : `<p>This is the last lesson of the course.</p>`}</nav>`,
  };
}

function lesson(course, name, where) {
  const folder = join(courses, course, name);
  const facts = JSON.parse(read(folder, "lesson.json"));
  const [, ...sections] = `\n${read(folder, "lesson.md")}`.split(/\n## /);
  const intro = read(folder, "lesson.md").split("\n## ")[0].replace(/^# .*\n/, "");
  const titles = sections.map((s) => s.split("\n")[0]).filter((t) => t.startsWith("Step: ")).map((t) => t.slice(6));
  const all = programs(facts);
  for (const i of all) { i.code = read(folder, i.file); i.steps = steps(i.code, titles); }
  const results = existsSync(join(folder, "results.json")) ? JSON.parse(read(folder, "results.json")) : { runs: {}, comparisons: {} };
  // A result of another version of the program is not shown as this one's.
  for (const i of all) if (results.runs[i.id]?.state === "RAN" && results.runs[i.id].inputs !== inputs(folder, facts, i)) results.runs[i.id] = { state: "NOT_RUN" };
  const code = (title) => `<div class="code${title === null ? " whole" : ""}">${all.map((i) => `<section data-code="${i.id}"><h4>${html(i.tool ?? i.name)}${i.made ? ` <small>${html(i.made.toLowerCase())}</small>` : ""}</h4>${
    title === null ? `<p><a href="${base(i.file)}" download>Download ${html(base(i.file))}</a></p>` : ""}<pre><code>${
    title === null ? coloured(i.code, i.id) : i.steps[title] ? coloured(i.steps[title], i.id) : "Not available in this tool"}</code></pre></section>`).join("")}</div>`;
  // The figures of a step, in the chosen language: BioLang's for an SDK that draws the same, a reference's own.
  const own = facts.implementations[0], made = results.figures ?? {};
  // How the numbers a reference drew from agree with BioLang's, by the run's comparisons.
  const agreement = (f, i) => {
    const rows = (results.comparisons?.[i.id] ?? []).filter((c) => c.table === f.numbers);
    if (!f.numbers || !rows.length) return "";
    const same = rows.reduce((n, c) => n + c.same, 0), all = rows.reduce((n, c) => n + c.rows, 0);
    return ` Its numbers, in ${html(f.numbers)}: ${same === all ? `all ${all.toLocaleString("en-US")}` : `${same.toLocaleString("en-US")} of ${all.toLocaleString("en-US")}`} the same as BioLang's${same === all ? "" : `; the rest are explained under <a href="#comparison">Comparison</a>`}.`;
  };
  const figures = (title) => (facts.figures ?? []).filter((f) => f.step === title).map((f) => `<div class="code figures">${all.map((i) => {
    const got = made[f.file]?.[i.id], shown = got?.file ?? (got?.state === "SAME" ? made[f.file].biolang.file : null);
    const said = i === own ? `Drawn by BioLang, as ${html(f.file)}.`
      : got?.state === "SAME" ? `Drawn by the ${html(i.name)} package: byte for byte the same as BioLang's${got.as !== f.file ? `, saved as ${html(got.as)} and the same once drawn` : ""}.`
      : got?.state === "DIFFERENT" ? "Not the same as BioLang's: a bug."
      : got?.state === "SAVED" ? `Drawn by ${html(i.tool)}${f.notes?.[i.id] ? `. ${html(f.notes[i.id])}` : ""}.${agreement(f, i)}` : i.tool ? `${html(i.tool)} draws no such figure here.` : "Not run yet.";
    return `<section data-code="${i.id}"><h4>${html(i.tool ?? i.name)}</h4>${shown ? `<figure><img src="${shown}" alt="${html(f.what)}" loading="lazy"><figcaption>${html(f.what)}. ${said}</figcaption></figure>` : `<p>${said}</p>`}</section>`;
  }).join("")}</div>`).join("");
  const packed = zip(name, bundle(folder, facts));
  const body = [];
  for (const section of sections) {
    const title = section.split("\n")[0], text = section.slice(title.length);
    if (title === "Data") {
      body.push(`<h2 id="setup">Setup</h2><p><a href="${name}.zip" download>Download this lesson</a> (${size(packed.length)}): the programs of every language. Unpack it, put the data in a folder <code>data</code> inside it from the links under <a href="#data">Data</a>, and open a terminal in its folder.</p><p>Install only what the language you work in needs. The <code>bl</code> program is for BioLang code; the packages for the other languages carry BioLang themselves.</p>` + `<div class="code">${all.map((i) => {
        const s = setup[i.id], v = (t) => html(t.replaceAll("{version}", facts.biolang));
        return `<section data-code="${i.id}"><h4>${html(i.name)}</h4><p>${html(s.needs)}.${i.note ? ` ${html(i.note)}` : ""}</p>${s.text ? `<p>${s.text.replaceAll("{version}", facts.biolang)}</p>` : ""}${s.install ? `<pre><code>${v(s.install)}</code></pre>` : ""}`
          + (s.check ? `<p>Check it: <code>${v(s.check)}</code></p>` : "") + `<p>Run the lesson: <code>${html(i.run)}</code></p></section>`;
      }).join("")}</div>`);
      body.push(`<h2 id="data">Data</h2>${markdown(text)}${facts.datasets.map((d) => d.archive
        ? `<p>${html(d.title)}, ${size(d.bytes)}: the file <code>${html(d.archive.member)}</code> of <a href="${d.url}">this archive</a> (${size(d.archive.bytes)}), from <a href="${d.page}">its own page</a>. Unpack the archive once and copy the file to <code>${html(d.path)}</code>.</p>`
        : `<p><a href="${d.url}">${html(d.title)}</a>, ${size(d.bytes)}, from <a href="${d.page}">its own page</a>. Save it as <code>${html(d.path)}</code>.</p>`).join("")}`);
      body.push(`<h3>Read the data</h3>${code("")}`);
    } else if (title.startsWith("Step: ")) {
      const t = title.slice(6);
      body.push(`<h2>${html(t.replace(/\.$/, ""))}</h2>${markdown(text)}${code(t)}${figures(t)}`);
      if (t === titles.at(-1)) body.push(`<h2 id="result">What you should see</h2><pre><code>${html(results.runs.biolang?.output ?? "")}</code></pre>`);
    } else if (title === "Exercises") {
      const e = facts.exercises;
      body.push(`<h2>Exercises</h2>${markdown(text)}<details><summary>Answers</summary><ol>${e.answers.map((a) => `<li>${html(a)}</li>`).join("")}</ol><pre><code>${html(read(folder, e.file).trimEnd())}</code></pre></details>`);
    } else body.push(`<h2>${html(title)}</h2>${markdown(text)}`);
  }
  const n = facts.names;
  body.push(`<h2>The same thing in other tools</h2><div class="scroll"><table><tr><th>What</th>${n.columns.map((c) => `<th>${html(c)}</th>`).join("")}</tr>${
    n.rows.map(([a, ...r]) => `<tr><td>${html(a)}</td>${r.map((c) => `<td>${/[(=]/.test(c) ? `<code>${html(c)}</code>` : html(c)}</td>`).join("")}</tr>`).join("")}</table></div>`);
  body.push(`<h2 id="comparison">Comparison</h2>${comparison(facts, results)}<h3>Why they differ</h3><ul>${facts.explained.map((d) => `<li>${inline(d)}</li>`).join("")}</ul>`);
  body.push(`<h2 id="script">The whole script</h2><p>Each one runs from the folder of <a href="${name}.zip" download>the lesson's download</a>, which has, for JavaScript, Dart, .NET, Go and C, the project file too, with the data from the links under <a href="#data">Data</a>.</p>${code(null)}`);
  const s = facts.source;
  body.push(`<h2>Source</h2><p>Follows <a href="${s.url}">${html(s.title)}</a> by the ${html(s.authors)}, <a href="${s.licenceUrl}">${html(s.licence)}</a>${s.doi ? ", " : ""}${s.doi ? `<a href="https://doi.org/${s.doi}">doi:${s.doi}</a>` : ""}. ${html(s.changed)}</p>${facts.upstream ? `<p>The course's own pages, unchanged: ${facts.upstream.map((u) => `<a href="${u.url}">${html(u.title)}</a>`).join(", ")}.</p>` : ""}`);
  const choose = `<label class="choose">Work in <select id="language">${facts.implementations.map((i) => `<option value="${i.id}">${html(i.name)}</option>`).join("")}<optgroup label="Other tools">${
    facts.references.map((i) => `<option value="${i.id}">${html(i.name)} (${html(i.tool)})</option>`).join("")}</optgroup></select></label>
<label class="choose">compare with <select id="beside"><option value="">nothing</option>${
    facts.references.map((i, n) => `<option value="${i.id}"${n === 0 ? " data-first" : ""}>${html(i.tool)} (${html(i.name)})</option>`).join("")}<optgroup label="BioLang in another language">${
    facts.implementations.map((i) => `<option value="${i.id}">${html(i.name)}</option>`).join("")}</optgroup></select></label>`;
  let contents = "";
  const text = body.join("\n").replace(/<h2(?: id="([^"]+)")?>(.*?)<\/h2>/g, (_, id, title) => {
    id ??= slug(title);
    contents += `<li><a href="#${id}">${title}</a></li>`;
    return `<h2 id="${id}">${title}</h2>`;
  });
  write(`${course}/${name}/index.html`, page(`${facts.title} - BioLang Learn`, facts.summary,
    `<main class="lesson"><details class="toc" open><summary>On this page</summary><ul>${contents}</ul></details><article>${where.top}<h1>${html(facts.title)}</h1><p class="meta"><a href="ROOT/index.html?category=${encodeURIComponent(facts.category)}">${html(facts.category)}</a>, ${html(facts.level.toLowerCase())}, about ${facts.minutes} minutes. You need to know: ${facts.needs.map((x) => x[0].toLowerCase() + x.slice(1)).map(html).join("; ")}.</p>
<p class="tags">Tags: ${facts.tags.map((t) => `<a href="ROOT/index.html?q=${encodeURIComponent(t)}">${html(t)}</a>`).join(", ")}</p>
${markdown(intro)}<div class="bar">${choose}</div>${text}${where.end}</article></main>`));
  writeFileSync(join(out, course, name, `${name}.zip`), packed);
  if (existsSync(join(folder, "figures"))) cpSync(join(folder, "figures"), join(out, course, name, "figures"), { recursive: true });
  // Each whole script on its own, beside the page.
  for (const i of all) writeFileSync(join(out, course, name, base(i.file)), i.code);
  return { ...facts, path: `${course}/${name}/index.html` };
}

const size = (bytes) => (bytes < 1e6 ? `${Math.round(bytes / 1024)} KB` : `${(bytes / 1048576).toFixed(1)} MB`);
const SYSTEM = { win32: "Windows", darwin: "macOS", linux: "Linux" };
const STATE = { NOT_RUN: "Not run yet", ERROR: "Failed" };
const REASON = { SEARCH: "stops its search at another point", METHOD: "uses another method", DEFAULTS: "has other settings", VERSION: "is another version", RANDOM: "draws other random numbers", REFERENCE: "has an error", DATA: "has other data" };

/** The results of every tool, how close they are gene by gene, and each SDK. Nothing here is typed by hand. */
function comparison(facts, { runs, comparisons, proof }) {
  const table = (head, rows) => `<div class="scroll"><table><tr>${head.map((h) => `<th>${h}</th>`).join("")}</tr>${rows.map((r) => `<tr>${r.map((c) => `<td>${c}</td>`).join("")}</tr>`).join("")}</table></div>`;
  const ran = (id) => runs[id]?.state === "RAN", number = (v) => (/^\d+$/.test(String(v)) ? Number(v).toLocaleString("en-US") : html(v));
  const value = (p, check) => {
    if (p.without?.includes(check.table)) return "Not available";
    return ran(p.id) ? number(runs[p.id].output.match(new RegExp(check.pattern))[1]) : STATE[runs[p.id]?.state] ?? STATE.NOT_RUN;
  };
  const own = facts.implementations[0], sdks = facts.implementations.slice(1);
  const agree = (p) => ran(p.id) && comparisons[p.id]?.every((r) => r.state === "MATCH");
  const tools = [...facts.references, own], title = (p) => (p === own ? (sdks.every(agree) ? "BioLang and all SDKs" : "BioLang") : html(p.tool));
  const seconds = (p) => (ran(p.id) ? `${runs[p.id].seconds.toFixed(1)} s` : STATE[runs[p.id]?.state] ?? STATE.NOT_RUN);
  const shown = facts.checks.filter((c) => !c.hidden);
  const results = table(["Result", ...tools.map(title)], [...shown.map((c) => [html(c.what), ...tools.map((p) => value(p, c))]), ["Time, with starting", ...tools.map(seconds)]]);

  const refs = facts.references.filter((p) => ran(p.id));
  const share = (r) => (r.state === "MATCH" ? "All" : r.share > 0.9995 ? "More than 99.9%" : `${(100 * r.share).toFixed(r.share > 0.95 ? 1 : 0)}%`);
  const gap = (x) => (x < 1e-4 ? "below 0.01%" : `${(100 * x).toFixed(x < 1e-3 ? 2 : 1)}%`);
  // What a row of a table is: a gene unless the table says otherwise ("rows": "samples").
  const rowsOf = (t) => t.rows ?? "genes";
  const close = facts.tables.map((t) => `<h4>${html(t.what)}</h4>${table([`${rowsOf(t)[0].toUpperCase()}${rowsOf(t).slice(1)} with the same value as BioLang`, ...refs.map((p) => html(p.tool))],
    [...t.columns, ...(hasList(t) ? ["list"] : [])].map((c) => [html(facts.columns[c]), ...refs.map((p) => {
      const r = comparisons[p.id].find((x) => x.table === t.file && x.column === c);
      return r ? share(r) + (r.state !== "MATCH" && r.typical !== undefined && r.typical !== null ? `, typical gap ${gap(r.typical)}` : "") : "Not available";
    })]))}`).join("");
  const why = refs.map((p) => {
    const reasons = [...new Set(comparisons[p.id].filter((r) => r.reason).map((r) => r.reason))];
    const match = comparisons[p.id].filter((r) => r.state === "MATCH").length;
    return `<li>${html(p.tool)}: ${match} of ${comparisons[p.id].length} comparisons match in every row. ${reasons.length ? `The others are counted as different: it ${reasons.map((r) => REASON[r]).join(", and ")}.` : ""}</li>`;
  }).join("");
  const proved = proof?.state === "PROVED" ? `<p><strong>Checked:</strong> ${html(facts.proof.what)} ${facts.tables.map((t) => {
    const r = proof.rows.find((x) => x.table === t.file && x.column === "list");
    if (r) return `${html(t.what)}: ${number(r.shared)} of ${number(r.rows)} ${rowsOf(t)} the same.`;
    const all = proof.rows.filter((x) => x.table === t.file), same = all.reduce((n, x) => n + x.same, 0), of = all.reduce((n, x) => n + x.rows, 0);
    return `${html(t.what)}: ${same === of ? "all" : number(same) + " of"} ${number(of)} values the same.`;
  }).join(" ")}</p>` : "";

  const state = (p) => (agree(p) ? "Same as BioLang" : ran(p.id) ? "Different: a bug" : STATE[runs[p.id]?.state] ?? STATE.NOT_RUN);
  const each = table(["", "Result", "Version", "Time", "Run on"], [
    ...facts.implementations.map((p) => { const run = runs[p.id] ?? {}; return [html(p.name), p === own ? "" : state(p), html(run.build ?? run.version ?? ""), ran(p.id) ? seconds(p) : "", ran(p.id) ? `${html(run.system.replace(/^\w+/, (x) => SYSTEM[x] ?? x))}, ${run.date}` : ""]; }),
    ...facts.references.map((p) => { const run = runs[p.id] ?? {}; return [html(p.tool), "See above", html(run.version ?? ""), ran(p.id) ? seconds(p) : "", ran(p.id) ? `${html(run.system.replace(/^\w+/, (x) => SYSTEM[x] ?? x))}, ${run.date}` : ""]; }),
    ...platforms.map((p) => [html(p.name), facts.platforms?.[p.id] ?? STATE.NOT_RUN, "", "", ""])]);
  const left = sdks.filter((p) => !ran(p.id)).length;
  return `${results}${left ? `<p>${left} of ${sdks.length} SDKs are not run yet.</p>` : ""}
<details><summary>Value by value</summary><p>The same means three digits for a number, and 2% for a p-value.</p>${close}<ul>${why}</ul></details>
<details><summary>Every language, with versions</summary><p>Same as BioLang means every value of every gene to nine digits, and a p-value to eight. Further than that, programs built by different compilers can round in the last bit.</p>${each}</details>${proved}`;
}

/** One category from the list, and at most five tags: more would only be noise. */
function sorted(l) {
  if (!categories.includes(l.category)) throw new Error(`${l.title}: the category "${l.category}" is not in categories.json`);
  if (!l.tags?.length || l.tags.length > 5) throw new Error(`${l.title}: give it one to five tags`);
  return l;
}

const made = [];
for (const course of readdirSync(courses)) {
  if (!existsSync(join(courses, course, "course.json"))) continue;
  const c = { ...JSON.parse(read(courses, course, "course.json")), id: course, lessons: [] };
  const names = readdirSync(join(courses, course)).sort().filter((name) => existsSync(join(courses, course, name, "lesson.json")))
    .map((name) => ({ name, title: JSON.parse(read(courses, course, name, "lesson.json")).title }));
  names.forEach(({ name }, at) => c.lessons.push(lesson(course, name, place(course, c.title, names, at))));
  made.push(c);
}
/** About how long a course takes, from its lessons' minutes. */
const duration = (minutes) => (minutes < 90 ? `${minutes} min` : `about ${Math.round(minutes / 30) / 2} hours`.replace(".5 hours", "½ hours"));
const levels = (ls) => [...new Set(ls.map((l) => l.level))].join(" to ");
// Each course has its own page: its lessons in order, and where it comes from.
for (const c of made) {
  const minutes = c.lessons.reduce((n, l) => n + l.minutes, 0), s = c.lessons[0]?.source;
  write(`${c.id}/index.html`, page(`${c.title} - BioLang Learn`, c.summary, `<main><p class="up"><a href="../index.html">All courses and lessons</a></p><h1>${html(c.title)}</h1>
<p class="lead">${html(c.summary)}</p><p class="meta">${c.lessons.length} lessons, ${duration(minutes)}, ${html(levels(c.lessons).toLowerCase())}.${s ? ` Follows <a href="${s.url}">${html(s.title)}</a> by the ${html(s.authors)}, <a href="${s.licenceUrl}">${html(s.licence)}</a>.` : ""}</p>
<ol class="list steps">${c.lessons.map((l) => `<li><a href="${l.path.slice(c.id.length + 1)}"><b>${html(l.title)}</b><span>${l.minutes} min</span><i>${html(l.summary)}</i></a></li>`).join("")}</ol>
${c.lessons[0] ? `<p><a href="${c.lessons[0].path.slice(c.id.length + 1)}">Start with lesson 1: ${html(c.lessons[0].title)}</a></p>` : ""}</main>`));
  c.minutes = minutes;
}
const words = (l) => [l.title, l.summary, l.category, ...l.tags, ...(l.references ?? []).map((o) => o.tool), ...(l.names?.rows ?? []).flat(), ...(l.words ?? [])].join(" ").toLowerCase();
const row = (l, kind) => `<li data-category="${html(sorted(l).category)}" data-words="${html(words(l))}"><a href="${l.path}"><b>${html(l.title)}</b><span>${html(l.category)}</span><span>${kind}</span><span>${html(l.level)}</span><span>${l.time ?? `${l.minutes} min`}</span><i>${html(l.summary)}</i></a></li>`;
const listed = JSON.parse(read(here, "listed.json"));
write("index.html", page("Learn bioinformatics - BioLang Learn", "Real analyses in BioLang, Python, R and five more languages, checked against the original tools.", `<main><h1>Learn bioinformatics</h1>
<p class="lead">Real analyses in BioLang, Python, R and five more languages, checked against the original tools.</p>
<p class="search"><label for="search">Search lessons</label><input id="search" type="search" placeholder="Topic, function or tool, such as DESeq2"></p>
<p class="filter" id="categories" role="group" aria-label="Category" data-few="${made.flatMap((m) => m.lessons).length + listed.length < 15}" hidden><button type="button" data-filter="" aria-pressed="true">All</button>${
  categories.map((c) => [c, [...made.flatMap((m) => m.lessons), ...listed].filter((l) => l.category === c).length]).filter(([, n]) => n)
    .map(([c, n]) => `<button type="button" data-filter="${html(c)}" aria-pressed="false">${html(c)} (${n})</button>`).join("")}</p>
<p>New here? <a href="https://www.biolang.dev/docs/tutorials/hello-genomics.html">Start with a first analysis</a>.</p>
<section><h2>Courses</h2><p class="note">Each course is a series of lessons on one study, in order.</p><ul class="list">${made.map((c) => `<li id="${c.id}" data-category="${html([...new Set(c.lessons.map((l) => l.category))].join("|"))}" data-words="${html([c.title, c.summary, ...c.lessons.map(words)].join(" ").toLowerCase())}"><a href="${c.id}/index.html"><b>${html(c.title)}</b><span>${html(c.lessons[0]?.category ?? "")}</span><span>${c.lessons.length} lessons</span><span>${html(levels(c.lessons))}</span><span>${duration(c.minutes)}</span><i>${html(c.summary)}</i></a></li>`).join("")}</ul></section>
<section id="lessons" data-results hidden><h2>Lessons</h2><ul class="list">${made.flatMap((c) => c.lessons.map((l) => row({ ...l, summary: `${l.summary} In the course ${c.title}.` }, "Lesson"))).join("")}</ul></section>
<section><h2>Tutorials, books and practice</h2><ul class="list" data-few="8">${listed.map((l) => row(l, l.type)).join("")}</ul><p><button type="button" id="more" hidden>Show all ${listed.length}</button></p></section>
<p id="none" hidden>Nothing found. Try another word, or look in the <a href="https://www.biolang.dev/docs/">documentation</a>.</p></main>`));
cpSync(join(here, "design"), join(out, "design"), { recursive: true });
for (const f of ["learn.css", "learn.js", "favicon.svg"]) copyFileSync(join(here, f), join(out, f));
console.log(`${made.flatMap((c) => c.lessons).length} lessons, ${listed.length} other entries in ${out}`);
