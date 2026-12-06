// Light and dark follow the editor: both read and write the same saved choice. Images marked
// `{ .themed }` in the Markdown have a `-dark` file beside them, shown on the dark theme.
(() => {
  const KEY = "rna_draw.theme";
  const scheme = () => document.body.getAttribute("data-md-color-scheme");
  const choices = [...document.querySelectorAll("[data-md-component=palette] input")];

  function follow(saved) {
    const wanted = saved === "dark" ? "slate" : saved === "light" ? "default" : null;
    if (wanted && wanted !== scheme()) choices.find((choice) => choice.getAttribute("data-md-color-scheme") === wanted)?.click();
  }

  function swapImages() {
    const dark = scheme() === "slate";
    for (const image of document.querySelectorAll("img.themed")) {
      const light = image.dataset.light ?? (image.dataset.light = image.getAttribute("src"));
      const wanted = dark ? light.replace(/(\.\w+)$/, "-dark$1") : light;
      if (image.getAttribute("src") !== wanted) image.setAttribute("src", wanted);
    }
  }

  follow(localStorage.getItem(KEY));
  swapImages();
  for (const choice of choices) choice.addEventListener("change", () => localStorage.setItem(KEY, scheme() === "slate" ? "dark" : "light"));
  new MutationObserver(swapImages).observe(document.body, { attributes: true, attributeFilter: ["data-md-color-scheme"] });
  addEventListener("storage", (event) => event.key === KEY && follow(event.newValue));
})();
