import { cp, mkdir, rm } from "node:fs/promises";
await rm("dist", { recursive: true, force: true });
await mkdir("dist");
for (const path of [
  "index.html",
  "styles.css",
  "app.js",
  ".nojekyll",
  "assets",
]) {
  await cp(path, `dist/${path}`, { recursive: true });
}
console.log("Static site built in dist/ (all URLs are relative).");
