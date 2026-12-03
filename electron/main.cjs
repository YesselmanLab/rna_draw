/**
 * Desktop shell: one window showing the web editor (web/dist), native menus,
 * native open and save dialogs, remembered window size. No drawing logic here.
 */
const { app, BrowserWindow, Menu, dialog, net, protocol, shell } = require("electron");
const { readFileSync, writeFileSync } = require("node:fs");
const { readFile } = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");

const WEB = app.isPackaged ? path.join(process.resourcesPath, "web") : path.join(__dirname, "..", "web", "dist");
const ORIGIN = "app://rna-draw";
const OPEN_TYPES = ["dbn", "db", "fa", "fasta", "txt", "ct", "bpseq", "json", "jsonl", "csv", "tsv", "parquet"];

/** Window size and the last folder used, kept between runs. */
const settingsPath = () => path.join(app.getPath("userData"), "settings.json");
function readSettings() {
  try {
    return JSON.parse(readFileSync(settingsPath(), "utf8"));
  } catch {
    return {};
  }
}
let settings = {};
function remember(change) {
  settings = { ...settings, ...change };
  writeFileSync(settingsPath(), JSON.stringify(settings));
}

/** @type {BrowserWindow | null} */
let window = null;
const send = (command, payload) => window?.webContents.send("command", command, payload);

async function openFile(filePath) {
  remember({ folder: path.dirname(filePath) });
  send("open-file", { name: path.basename(filePath), content: await readFile(filePath) }); // bytes: a Parquet table is not text
}

async function chooseFile() {
  const { filePaths } = await dialog.showOpenDialog(window, {
    defaultPath: settings.folder,
    properties: ["openFile"],
    filters: [{ name: "Structures and drawings", extensions: OPEN_TYPES }, { name: "All files", extensions: ["*"] }],
  });
  if (filePaths[0]) await openFile(filePaths[0]);
}

function menu() {
  const item = (label, accelerator, command) => ({ id: command, label, accelerator, click: () => send(command) });
  return Menu.buildFromTemplate([
    ...(process.platform === "darwin" ? [{ role: "appMenu" }] : []),
    {
      label: "File",
      submenu: [
        { id: "open", label: "Open…", accelerator: "CmdOrCtrl+O", click: chooseFile },
        item("Save", "CmdOrCtrl+S", "save"),
        { type: "separator" },
        item("Export SVG", "CmdOrCtrl+E", "export-svg"),
        item("Export PNG", "CmdOrCtrl+Shift+E", "export-png"),
        { type: "separator" },
        { role: process.platform === "darwin" ? "close" : "quit" },
      ],
    },
    {
      label: "Edit",
      submenu: [
        item("Undo", "CmdOrCtrl+Z", "undo"),
        item("Redo", "CmdOrCtrl+Shift+Z", "redo"),
        { type: "separator" },
        { role: "cut" },
        { role: "copy" },
        { role: "paste" },
        { role: "selectAll" },
      ],
    },
    {
      label: "View",
      submenu: [
        item("Style Tool", "CmdOrCtrl+1", "tool-select"),
        item("Move Tool", "CmdOrCtrl+2", "tool-move"),
        item("Rotate Tool", "CmdOrCtrl+3", "tool-rotate"),
        item("Edit Tool", "CmdOrCtrl+4", "tool-edit"),
        { type: "separator" },
        item("Fit to Window", "CmdOrCtrl+0", "fit"),
        item("Zoom In", "CmdOrCtrl+=", "zoom-in"),
        item("Zoom Out", "CmdOrCtrl+-", "zoom-out"),
        { type: "separator" },
        item("Switch Theme", "CmdOrCtrl+Shift+T", "theme"),
        { type: "separator" },
        { role: "togglefullscreen" },
        { role: "toggleDevTools" },
      ],
    },
    { role: "windowMenu" },
  ]);
}

function createWindow() {
  window = new BrowserWindow({
    icon: path.join(__dirname, "icon.png"),
    width: 1440,
    height: 900,
    minWidth: 900,
    minHeight: 600,
    ...settings.bounds,
    title: "rna_draw",
    webPreferences: { preload: path.join(__dirname, "preload.cjs"), contextIsolation: true, sandbox: true, nodeIntegration: false },
  });
  const { webContents } = window;
  // The window only ever shows the editor: links open in the browser, nothing navigates away.
  webContents.setWindowOpenHandler(({ url }) => {
    if (url.startsWith("https://")) shell.openExternal(url);
    return { action: "deny" };
  });
  webContents.on("will-navigate", (event, url) => {
    if (!url.startsWith(ORIGIN)) event.preventDefault();
  });
  // Save and Export arrive as downloads from the page; ask where each one goes.
  webContents.session.on("will-download", (_event, download) => {
    const target = dialog.showSaveDialogSync(window, {
      defaultPath: path.join(settings.folder ?? app.getPath("documents"), download.getFilename()),
    });
    if (!target) return download.cancel();
    remember({ folder: path.dirname(target) });
    download.setSavePath(target);
  });
  window.on("close", () => remember({ bounds: window.getBounds() }));
  window.on("closed", () => (window = null));
  window.loadURL(`${ORIGIN}/index.html`);
}

protocol.registerSchemesAsPrivileged([{ scheme: "app", privileges: { standard: true, secure: true, supportFetchAPI: true, stream: true } }]);

app.whenReady().then(() => {
  app.dock?.setIcon(path.join(__dirname, "icon.png")); // the Dock shows Electron's own icon when run unpackaged
  settings = readSettings();
  // Serve web/dist from app://rna-draw/ so the WebAssembly engine and its worker load as on a web server.
  protocol.handle("app", (request) => {
    const file = path.join(WEB, decodeURIComponent(new URL(request.url).pathname));
    if (path.relative(WEB, file).startsWith("..")) return new Response(null, { status: 403 });
    return net.fetch(pathToFileURL(file).toString());
  });
  Menu.setApplicationMenu(menu());
  createWindow();
  app.on("activate", () => window ?? createWindow());
});

app.on("window-all-closed", () => {
  if (process.platform !== "darwin") app.quit();
});
