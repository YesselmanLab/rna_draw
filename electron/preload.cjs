/** The one bridge from the shell to the editor: menu commands and opened files (see web/src/App.svelte). */
const { contextBridge, ipcRenderer } = require("electron");

contextBridge.exposeInMainWorld("rnaDrawHost", {
  onCommand: (run) => ipcRenderer.on("command", (_event, command, payload) => run(command, payload)),
});
