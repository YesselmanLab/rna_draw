/**
 * <rna-draw structure="((((....))))" sequence="GGCAGAAAUGCC"></rna-draw>: an rna_draw drawing on any web page.
 *
 * Load this file once (`<script type="module" src=".../embed.js">`). The drawing comes from the editor
 * served beside it, in a frame; it can be panned and zoomed. Attributes: `structure` (dot-bracket),
 * `sequence`, `name`, `theme` ("light" or "dark"), and `editor` to show the whole editor instead of
 * the figure alone. Size it with CSS; it is 420px tall unless told otherwise.
 */
const EDITOR = new URL("./", import.meta.url);
const LINKED = ["structure", "sequence", "name", "theme"];

class RnaDraw extends HTMLElement {
  static observedAttributes = [...LINKED, "editor"];
  #frame = document.createElement("iframe");

  constructor() {
    super();
    this.#frame.style.cssText = "width:100%;height:100%;border:0;display:block";
    this.attachShadow({ mode: "open" }).innerHTML = "<style>:host{display:block;height:420px}</style>";
    this.shadowRoot.append(this.#frame);
  }

  connectedCallback() {
    this.#show();
  }

  attributeChangedCallback() {
    if (this.isConnected) this.#show();
  }

  #show() {
    const link = new URLSearchParams(LINKED.filter((key) => this.getAttribute(key)).map((key) => [key, this.getAttribute(key)]));
    if (!this.hasAttribute("editor")) link.set("view", "figure");
    this.#frame.title = this.getAttribute("name") || "RNA secondary structure";
    this.#frame.src = `${EDITOR}#${link}`;
  }
}

customElements.define("rna-draw", RnaDraw);
