// Shows the code in the reader's language, and searches the list. Without it every language is shown.
const choose = document.getElementById("language"), beside = document.getElementById("beside");
if (choose) {
  const remembered = (key) => { try { return localStorage.getItem(key) ?? ""; } catch { return ""; } };
  const has = (select, value) => [...select.options].some((o) => o.value === value);
  if (has(choose, remembered("language"))) choose.value = remembered("language");
  if (has(beside, remembered("beside"))) beside.value = remembered("beside");
  const show = () => {
    for (const s of document.querySelectorAll("[data-code]")) s.hidden = s.dataset.code !== choose.value && s.dataset.code !== beside.value;
    for (const c of document.querySelectorAll(".code")) c.classList.toggle("two", beside.value !== "" && beside.value !== choose.value);
    try { localStorage.setItem("language", choose.value); localStorage.setItem("beside", beside.value); } catch { /* not kept */ }
  };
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
    for (const item of document.querySelectorAll("[data-words]")) {
      item.hidden = (category !== "" && item.dataset.category !== category) || !words.every((w) => item.dataset.words.includes(w));
      if (!item.hidden) shown += 1;
    }
    for (const part of document.querySelectorAll("main section")) part.hidden = !part.querySelector("[data-words]:not([hidden])");
    for (const f of filters) f.setAttribute("aria-pressed", String(f.dataset.filter === category));
    document.getElementById("none").hidden = shown > 0;
    // The address keeps the search, so that it can be shared.
    const now = new URLSearchParams();
    if (search.value.trim()) now.set("q", search.value.trim());
    if (category) now.set("category", category);
    try { history.replaceState(null, "", `${now.size ? `?${now}` : location.pathname}`); } catch { /* opened from disk */ }
  };
  for (const f of filters) f.addEventListener("click", () => { category = f.dataset.filter; find(); });
  document.getElementById("categories").hidden = false;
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
