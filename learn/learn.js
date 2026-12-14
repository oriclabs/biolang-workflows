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
  const find = () => {
    const words = search.value.toLowerCase().split(/\s+/).filter(Boolean);
    let shown = 0;
    for (const item of document.querySelectorAll("[data-words]")) shown += (item.hidden = !words.every((w) => item.dataset.words.includes(w))) ? 0 : 1;
    document.getElementById("none").hidden = shown > 0;
  };
  search.addEventListener("input", find);
  find();
}
