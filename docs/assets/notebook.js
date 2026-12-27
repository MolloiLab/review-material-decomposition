// Each code editor of Pluto asks for document.fonts.ready when it starts. Firefox then lays out the whole page, which takes up
// to 20 s for 288 editors, so one answer is used for half a second. This has to run before the scripts of Pluto.
(function () {
  const ready = Object.getOwnPropertyDescriptor(FontFaceSet.prototype, "ready").get;
  let answer = null, time = 0;
  Object.defineProperty(document.fonts, "ready", {
    configurable: true,
    get() {
      const now = performance.now();
      if (!answer || now - time > 500) { answer = ready.call(document.fonts); time = now; }
      return answer;
    },
  });
})();

document.addEventListener("DOMContentLoaded", () => {
  // The link to the chapters opens the chapter that the reader is at.
  const chapters = document.getElementById("site").dataset.chapters.split("\n").map((line) => line.split("\t"));
  const tab = document.querySelector(".tab-chapters");
  function mark() {
    for (const [id, address] of chapters) {
      const title = document.getElementById(id);
      if (title && title.getBoundingClientRect().top < 140) tab.href = address;
    }
  }
  let waiting = false;
  addEventListener("scroll", () => {
    if (waiting) return;
    waiting = true;
    requestAnimationFrame(() => { waiting = false; mark(); });
  }, { passive: true });

  // The eye next to a folded cell opens and closes its code. Pluto itself allows this only after a click on "View code".
  document.addEventListener("click", (e) => {
    const cell = e.target.closest?.(".foldcode")?.closest("pluto-cell.code_folded");
    if (!cell) return;
    e.stopPropagation();
    cell.classList.toggle("show_input");
    cell.classList.toggle("inspecting_hidden_code");
  }, { capture: true });

  // Pluto writes the cells after the page is loaded, and the equations move the text a little later. The page therefore goes to
  // the place in the address again until the text rests or the reader moves.
  const place = decodeURIComponent(location.hash.slice(1));
  if (!place) return;
  let moved = false;
  for (const kind of ["wheel", "touchstart", "keydown", "pointerdown"]) addEventListener(kind, () => { moved = true; }, { once: true, passive: true });
  const end = performance.now() + 20000;
  let last = null, still = 0;
  const timer = setInterval(() => {
    if (moved || still > 12 || performance.now() > end) return clearInterval(timer);
    const target = document.getElementById(place);
    if (!target) return;
    const y = Math.round(target.getBoundingClientRect().top + scrollY);
    still = y === last ? still + 1 : 0;
    if (y !== last) target.scrollIntoView({ behavior: "instant" });
    last = y;
  }, 250);
});
