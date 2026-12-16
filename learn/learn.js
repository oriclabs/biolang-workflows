// Shows the code in the reader's language, and searches the list. Without it every language is shown.
const choose = document.getElementById("language"), beside = document.getElementById("beside");
if (choose) {
  const remembered = (key) => { try { return localStorage.getItem(key); } catch { return null; } };
  const has = (select, value) => [...select.options].some((o) => o.value === value);
  if (has(choose, remembered("language"))) choose.value = remembered("language");
  // At first the tool the course itself uses is beside.
  if (remembered("beside") === null) beside.value = beside.querySelector("[data-first]")?.value ?? "";
  else if (has(beside, remembered("beside"))) beside.value = remembered("beside");
  // Two languages are side by side, except the whole scripts and on a phone, where they are tabs:
  // a long line needs the whole width.
  const narrow = matchMedia("(max-width: 42rem)");
  const show = () => {
    const wanted = (s) => s.dataset.code === choose.value || s.dataset.code === beside.value;
    for (const c of document.querySelectorAll(".code")) {
      c.querySelector(":scope > .tabs")?.remove();
      const shown = [...c.querySelectorAll(":scope > section")].filter(wanted);
      for (const s of c.querySelectorAll(":scope > section")) s.hidden = !wanted(s);
      const tabbed = shown.length === 2 && (c.classList.contains("whole") || narrow.matches);
      c.classList.toggle("two", shown.length === 2 && !tabbed);
      if (!tabbed) continue;
      const tabs = document.createElement("div");
      tabs.className = "tabs";
      tabs.setAttribute("role", "tablist");
      const pick = (id) => {
        c.dataset.tab = id;
        for (const s of shown) s.hidden = s.dataset.code !== id;
        for (const b of tabs.children) b.setAttribute("aria-selected", String(b.dataset.tab === id));
      };
      for (const s of shown) {
        const b = document.createElement("button");
        b.type = "button";
        b.setAttribute("role", "tab");
        b.dataset.tab = s.dataset.code;
        b.textContent = s.querySelector("h4").firstChild.textContent.trim();
        b.addEventListener("click", () => pick(s.dataset.code));
        tabs.append(b);
      }
      c.prepend(tabs);
      pick(shown.some((s) => s.dataset.code === c.dataset.tab) ? c.dataset.tab : choose.value);
    }
    try { localStorage.setItem("language", choose.value); localStorage.setItem("beside", beside.value); } catch { /* not kept */ }
  };
  narrow.addEventListener("change", show);
  choose.addEventListener("change", show);
  beside.addEventListener("change", show);
  show();
}
const search = document.getElementById("search");
if (search) {
  const filters = [...document.querySelectorAll("[data-filter]")], asked = new URLSearchParams(location.search);
  let category = filters.some((f) => f.dataset.filter === asked.get("category")) ? asked.get("category") : "";
  search.value = asked.get("q") ?? "";
  const find = () => {
    const words = search.value.toLowerCase().split(/\s+/).filter(Boolean);
    let shown = 0;
    // Single lessons are listed only for a search or a category; otherwise the courses stand for them.
    const asking = words.length > 0 || category !== "";
    for (const item of document.querySelectorAll("[data-words]")) {
      item.hidden = (category !== "" && !item.dataset.category.split("|").includes(category)) || !words.every((w) => item.dataset.words.includes(w));
      if (!item.hidden) shown += 1;
    }
    // A long list shows its first few until asked for all, or until a search narrows it.
    for (const list of document.querySelectorAll("[data-few]")) {
      const few = Number(list.dataset.few), items = [...list.children].filter((i) => !i.hidden);
      const cut = !asking && !list.dataset.all && items.length > few;
      items.forEach((i, n) => { if (cut && n >= few) i.hidden = true; });
      more.hidden = !cut;
    }
    for (const part of document.querySelectorAll("main section")) part.hidden = !part.querySelector("[data-words]:not([hidden])") || (part.dataset.results !== undefined && !asking);
    for (const f of filters) f.setAttribute("aria-pressed", String(f.dataset.filter === category));
    document.getElementById("none").hidden = shown > 0;
    // The address keeps the search, so that it can be shared.
    const now = new URLSearchParams();
    if (search.value.trim()) now.set("q", search.value.trim());
    if (category) now.set("category", category);
    try { history.replaceState(null, "", `${now.size ? `?${now}` : location.pathname}`); } catch { /* opened from disk */ }
  };
  const more = document.getElementById("more");
  more?.addEventListener("click", () => { more.closest("section").querySelector("[data-few]").dataset.all = "yes"; find(); });
  for (const f of filters) f.addEventListener("click", () => { category = f.dataset.filter; find(); });
  document.getElementById("categories").hidden = document.getElementById("categories").dataset.few === "true" && !category;
  search.addEventListener("input", find);
  find();
}
for (const pre of document.querySelectorAll("pre")) {
  const block = document.createElement("div"), copy = document.createElement("button");
  block.className = "block";
  copy.type = "button";
  copy.textContent = "Copy";
  copy.addEventListener("click", async () => {
    try { await navigator.clipboard.writeText(pre.textContent); copy.textContent = "Copied"; } catch { copy.textContent = "Select and copy"; }
    setTimeout(() => { copy.textContent = "Copy"; }, 1500);
  });
  pre.replaceWith(block);
  block.append(pre, copy);
}
const theme = document.getElementById("theme");
if (theme && window.BioLangTheme) {
  const name = () => { theme.textContent = BioLangTheme.get() === "dark" ? "Light" : "Dark"; theme.setAttribute("aria-label", `Use the ${theme.textContent.toLowerCase()} colours`); };
  theme.hidden = false;
  theme.addEventListener("click", () => BioLangTheme.toggle());
  document.addEventListener("biolang:theme", name);
  name();
}
// On a phone the contents start closed, above the lesson.
const contents = document.querySelector(".toc");
if (contents && matchMedia("(max-width: 69.99rem)").matches) contents.open = false;
// The contents mark the section being read: the last one whose heading is above the middle of the screen.
if (contents) {
  const links = [...contents.querySelectorAll("a[href^='#']")];
  const sections = links.map((a) => document.getElementById(decodeURIComponent(a.hash.slice(1))));
  let shown = null;
  const mark = () => {
    let at = 0;
    sections.forEach((s, i) => { if (s && s.getBoundingClientRect().top < innerHeight / 2) at = i; });
    if (links[at] === shown) return;
    shown?.removeAttribute("aria-current");
    shown = links[at];
    shown.setAttribute("aria-current", "location");
  };
  addEventListener("scroll", () => requestAnimationFrame(mark), { passive: true });
  mark();
}
