(function () {
  // Loads an animation when the reader gets close to it, and removes it when the reader is far away.
  const loading = new WeakSet();

  async function load(box) {
    if (!box.classList.contains("lazy-figure") || loading.has(box)) return;
    loading.add(box);
    try {
      const answer = await fetch(box.dataset.src);
      if (!answer.ok) throw new Error(answer.status);
      box.innerHTML = await answer.text();
      // Scripts that arrive as text do not run, so each one is replaced by a new copy.
      for (const old of box.querySelectorAll("script")) {
        const script = document.createElement("script");
        if (old.id) script.id = old.id;
        script.textContent = old.textContent;
        old.replaceWith(script);
      }
      box.classList.remove("lazy-figure");
    } catch (error) {
      const note = box.querySelector(".lazy-note");
      if (note) note.textContent = "The animation could not be loaded. Please reload the page.";
    }
    loading.delete(box);
  }

  function unload(box) {
    if (box.classList.contains("lazy-figure")) return;
    box.loopToken = null; // stops the player of the animation
    box.innerHTML = '<p class="lazy-note">Loading the animation</p>';
    box.classList.add("lazy-figure");
  }

  const near = new IntersectionObserver((entries) => {
    for (const e of entries) if (e.isIntersecting) load(e.target);
  }, { rootMargin: "800px 0px" });
  const far = new IntersectionObserver((entries) => {
    for (const e of entries) if (!e.isIntersecting) unload(e.target);
  }, { rootMargin: "4000px 0px" });
  document.querySelectorAll(".lazy-figure").forEach((box) => { near.observe(box); far.observe(box); });

  // The list of chapters: opens as a menu on a small screen, and marks the place of the reader.
  const side = document.querySelector(".chapters");
  if (!side) return;
  const button = document.querySelector(".menu-button");
  const show = (on) => {
    document.body.classList.toggle("menu-open", on);
    button.setAttribute("aria-expanded", String(on));
  };
  button.addEventListener("click", () => show(!document.body.classList.contains("menu-open")));
  side.addEventListener("click", (e) => { if (e.target.closest("a")) show(false); });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape") show(false); });

  const links = [...side.querySelectorAll('a[href^="#"]')];
  const places = links
    .map((link) => ({ link, target: document.getElementById(decodeURIComponent(link.hash.slice(1))) }))
    .filter((p) => p.target);
  const tab = document.querySelector(".tab-chapters");
  let now = null;
  function mark() {
    let here = null;
    for (const p of places) if (p.target.getBoundingClientRect().top < 140) here = p;
    if (here === now) return;
    now = here;
    for (const p of places) p.link.classList.toggle("here", p === here);
    if (!here) return;
    const chapter = here.link.closest(".chapter");
    if (side.dataset.view === "notebook") {
      side.querySelectorAll(".chapter").forEach((c) => c.classList.toggle("open", c === chapter));
      tab.href = chapter.dataset.page; // the other view opens at the same chapter
    }
    const a = here.link.getBoundingClientRect(), b = side.getBoundingClientRect();
    if (a.top < b.top + 20 || a.bottom > b.bottom - 20) side.scrollTop += a.top - b.top - b.height / 3;
  }
  let waiting = false;
  addEventListener("scroll", () => {
    if (waiting) return;
    waiting = true;
    requestAnimationFrame(() => { waiting = false; mark(); });
  }, { passive: true });
  mark();

  // The equations are drawn after the page is loaded and move the text, so the place in the address is found again.
  addEventListener("load", () => setTimeout(() => {
    const target = location.hash && document.getElementById(decodeURIComponent(location.hash.slice(1)));
    if (target) target.scrollIntoView({ behavior: "instant" });
    mark();
  }, 150));
})();
