/** What the desktop shell (electron/preload.cjs) adds to the page; absent in a browser. */
interface Window {
  rnaDrawHost?: {
    onCommand(run: (command: string, file?: { name: string; content: Uint8Array<ArrayBuffer> }) => void): void;
  };
}
