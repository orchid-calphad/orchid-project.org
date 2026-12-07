/* Version-pinned data URLs. v2026.10 intentionally resolves to the frozen root. */
(function () {
  var origin = "https://data.orchid-project.org/";
  var version = window.ORCHID_DATA_VERSION || "v2026.10.1";
  if (!/^v[0-9]{4}\.[0-9]{2}(?:\.[0-9]+)?$/.test(version)) throw new Error("Explicit ORCHID release required");
  var h = location.hostname;
  var remote = /(^|\.)orchid-project\.org$/.test(h) && h.indexOf("data.") !== 0;
  window.ORCHID_DATA = remote ? origin + (version === "v2026.10" ? "" : version + "/") : (window.ORCHID_LOCAL_DATA || "../data/");
  window.dataURL = function (p) { return window.ORCHID_DATA + p; };
  document.addEventListener("DOMContentLoaded", function () {
    if (!remote) return;
    document.querySelectorAll("a[href]").forEach(function (a) {
      var href = a.getAttribute("href");
      if (href.indexOf(origin) === 0 && href !== origin && href !== origin + "latest.json" && !/^v[0-9]{4}\.[0-9]{2}(?:\.[0-9]+)?\//.test(href.slice(origin.length))) {
        a.setAttribute("href", window.ORCHID_DATA + href.slice(origin.length));
      } else if (/^\.\.\/data\/(literature|phase-diagrams|hulls|phases|bibliography|espei|parquet|assessed-phase-assemblages)\//.test(href)) {
        a.setAttribute("href", window.ORCHID_DATA + href.slice("../data/".length));
      }
    });
  });
})();
