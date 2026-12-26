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

// The signed values stay readable with no script. Each figure has its own symmetric scale.
const choices = document.querySelector(".bench-choices");
function selectBenchmark(selected) {
  for (const button of choices.querySelectorAll("button")) {
    const active = button === selected;
    document.getElementById(button.getAttribute("aria-controls")).hidden = !active;
    button.setAttribute("aria-pressed", String(active));
  }
}
function plotDeviations(figure, limit) {
  figure.querySelectorAll(".bench-track, .bench-axis").forEach(node => node.remove());
  for (const value of figure.querySelectorAll("dd")) {
    const percent = parseFloat(value.textContent.replace("−", "-"));
    const offset = percent / limit * 50;
    const track = document.createElement("dd");
    track.className = "bench-track";
    track.setAttribute("aria-hidden", "true");
    track.style.setProperty("--point", (50 + offset) + "%");
    track.style.setProperty("--length", Math.abs(offset) + "%");
    track.append(document.createElement("i"));
    value.before(track);
  }
  const axis = document.createElement("div");
  axis.className = "bench-axis";
  axis.setAttribute("aria-hidden", "true");
  axis.innerHTML = `<div><span>−${limit}%</span><span>0</span><span>+${limit}%</span></div>`;
  figure.querySelector("dl").after(axis);
}
for (const figure of document.querySelectorAll(".deviations")) {
  plotDeviations(figure, Number(figure.dataset.limit));
}
choices.addEventListener("click", event => {
  const button = event.target.closest("button");
  if (button) selectBenchmark(button);
});
selectBenchmark(choices.querySelector('[aria-pressed="true"]'));
choices.hidden = false;

// Enhance the static coarse result with the exact same numeric CSV offered for download.
async function loadCylinderStudy() {
  const figure = document.querySelector("#cylinder figure");
  const response = await fetch(figure.querySelector(".bench-data").href);
  if (!response.ok) return;
  const [header, ...lines] = (await response.text()).trim().split(/\r?\n/);
  const columns = header.split(",");
  const series = lines.map(line => {
    const fields = line.split(",");
    const get = name => Number(fields[columns.indexOf(name)]);
    return [get("cells"), get("cylinder_faces"), get("C_D_error_pct"), get("C_L_error_pct"), get("delta_p_error_pct")];
  });
  if (!series.length || !series.every(row => row.every(Number.isFinite))) return;
  const select = figure.querySelector("select");
  for (const [cells, faces] of series) {
    select.add(new Option(`${cells.toLocaleString("en-US")} cells · ${faces} faces`));
  }
  const values = figure.querySelectorAll("dd:last-child");
  function showMesh() {
    const errors = series[select.selectedIndex].slice(2);
    values.forEach((value, i) => {
      const error = errors[i];
      value.textContent = (error < 0 ? "−" : "+") + Math.abs(error).toFixed(i === 1 ? 1 : 2) + "%";
    });
    plotDeviations(figure, Number(figure.dataset.limit));
  }
  select.addEventListener("change", showMesh);
  showMesh();
  figure.querySelector("figcaption span").hidden = true;
  figure.querySelector("label").hidden = false;
}
if (location.protocol !== "file:") loadCylinderStudy().catch(() => { /* Keep the static result offline. */ });

// Screenshots of Studio. Without script, the results view stays.
const views = document.querySelector(".views");
views.addEventListener("click", event => {
  const selected = event.target.closest("button");
  if (!selected) return;
  for (const button of views.querySelectorAll("button")) {
    const active = button === selected;
    button.setAttribute("aria-pressed", String(active));
    document.getElementById(button.getAttribute("aria-controls")).hidden = !active;
  }
});
views.hidden = false;
// Open the screenshot in the colour scheme that is on screen.
for (const link of document.querySelectorAll(".gallery a")) {
  link.addEventListener("click", () => {
    const image = link.querySelector("img");
    if (image.currentSrc) link.href = image.currentSrc;
  });
}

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
