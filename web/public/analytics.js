// Counts page visits to rnadraw.app with Cloudflare Web Analytics: no cookies, and nothing about the
// structures drawn. The editor and every documentation page load this file. It does nothing anywhere
// else: not in the desktop app, a local copy, or a drawing embedded on another page. Visitors in
// Nebraska are left out, because most of them are the lab itself. That check only answers yes or no
// and stores nothing; if it cannot be reached, the visit is counted.
if (["rnadraw.app", "www.rnadraw.app"].includes(location.hostname) && window.top === window) {
  fetch("https://nebraska-visitor-check.yesselmanlab.workers.dev/")
    .then((answer) => answer.json())
    .catch(() => ({ nebraska: false }))
    .then((visitor) => {
      if (visitor.nebraska) return;
      const beacon = document.createElement("script");
      beacon.type = "module";
      beacon.src = "https://static.cloudflareinsights.com/beacon.min.js";
      beacon.dataset.cfBeacon = JSON.stringify({ token: "4bb4a3f499394e62a20759f005cb639d" });
      document.head.append(beacon);
    });
}
