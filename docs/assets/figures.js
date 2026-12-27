// Loads an animation of the notebook when the reader gets close to it.
(function () {
  async function load(box) {
    const note = box.querySelector(".lazy-note");
    try {
      const answer = await fetch(box.dataset.src);
      if (!answer.ok) throw new Error(answer.status);
      box.innerHTML = await answer.text();
    } catch (error) {
      if (note) note.textContent = "The animation could not be loaded. Please reload the page.";
      return;
    }
    // Scripts that arrive as text do not run, so each one is replaced by a new copy.
    for (const old of box.querySelectorAll("script")) {
      const script = document.createElement("script");
      if (old.id) script.id = old.id;
      script.textContent = old.textContent;
      old.replaceWith(script);
    }
    box.style.aspectRatio = "";
    box.classList.remove("lazy-figure");
  }
  const near = new IntersectionObserver((entries) => {
    for (const entry of entries) {
      if (!entry.isIntersecting) continue;
      near.unobserve(entry.target);
      load(entry.target);
    }
  }, { rootMargin: "600px 0px" });
  document.querySelectorAll(".lazy-figure").forEach((box) => near.observe(box));
})();
