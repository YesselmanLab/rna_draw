// Counts page visits to rnadraw.app with Cloudflare Web Analytics: no cookies, and nothing about the
// structures drawn. The editor and every documentation page load this file. It does nothing anywhere
// else: not in the desktop app, a local copy, or a drawing embedded on another page.
if (["rnadraw.app", "www.rnadraw.app"].includes(location.hostname) && window.top === window) {
  const beacon = document.createElement("script");
  beacon.type = "module";
  beacon.src = "https://static.cloudflareinsights.com/beacon.min.js";
  beacon.dataset.cfBeacon = JSON.stringify({ token: "4bb4a3f499394e62a20759f005cb639d" });
  document.head.append(beacon);
}
