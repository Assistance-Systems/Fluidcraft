const menu = document.querySelector("#menu");
const links = document.querySelector("#links");
menu.hidden = false;
function toggleMenu(open) {
  menu.setAttribute("aria-expanded", String(open));
}
menu.addEventListener("click", () => toggleMenu(menu.getAttribute("aria-expanded") !== "true"));
links.addEventListener("click", () => toggleMenu(false));
document.addEventListener("keydown", event => {
  if (event.key === "Escape" && menu.getAttribute("aria-expanded") === "true") {
    toggleMenu(false);
    menu.focus();
  }
});

// Three views of the same saved finite-volume case.
const scene = document.querySelector(".scene");
const fields = document.querySelector(".fields");
const inspect = document.querySelector(".inspect");
const descriptions = {
  speed: scene.alt,
  pressure: "Pressure contours show lower pressure over the wing and higher pressure near the leading edge.",
  mesh: "A quadrilateral O-grid wraps around the airfoil with closely spaced layers near the wall."
};
fields.hidden = false;
fields.addEventListener("click", event => {
  const button = event.target.closest("button");
  if (!button) return;
  const field = button.dataset.field;
  scene.src = "images/naca2412-" + field + ".png";
  scene.alt = descriptions[field];
  inspect.href = scene.src;
  for (const choice of fields.querySelectorAll("button")) {
    choice.setAttribute("aria-pressed", String(choice === button));
    document.getElementById(choice.dataset.field).hidden = choice !== button;
  }
});

// Show the full unmasked data and the same scale as in the hero.
function openMedia(link, dialog, prepare) {
  if (!dialog.showModal) return;
  link.setAttribute("aria-haspopup", "dialog");
  link.addEventListener("click", event => {
    if (event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
    event.preventDefault();
    dialog.showModal();
    prepare();
  });
  dialog.addEventListener("click", event => {
    if (event.target === dialog) dialog.close();
  });
}

const plot = document.getElementById("plot");
openMedia(inspect, plot, () => {
  const image = scene.cloneNode();
  image.removeAttribute("class");
  const legend = document.querySelector(".example .legend:not([hidden])").cloneNode(true);
  legend.removeAttribute("id");
  plot.querySelector("figure").replaceChildren(image, legend);
});

// Without dialog support the link opens the video directly.
const film = document.getElementById("film");
const video = film.querySelector("video");
const watch = document.querySelector(".film-link");
if (video.canPlayType("video/mp4")) {
  openMedia(watch, film, () => video.play().catch(() => video.focus()));
  film.addEventListener("close", () => video.pause());
}
