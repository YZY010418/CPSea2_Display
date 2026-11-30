import { readFile, writeFile, mkdir } from "node:fs/promises";
import { chromium } from "@playwright/test";

// Export the exact header artwork; no generated or redrawn replacement.
const html = await readFile("index.html", "utf8");
const artwork = html.match(/<svg viewBox="0 0 32 32"[^>]*>([\s\S]*?)<\/svg/)[1];
const folder = "assets/branding";
await mkdir(folder, { recursive: true });
const browser = await chromium.launch({ channel: "chrome" });
try {
  const page = await browser.newPage({
    viewport: { width: 1024, height: 1024 },
    deviceScaleFactor: 1,
  });
  for (const [name, background] of [
    ["cpsea2-logo-transparent", ""],
    [
      "cpsea2-logo-qr",
      '<rect x="-4" y="-4" width="40" height="40" fill="#ffffff"/>',
    ],
  ]) {
    const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="1024" height="1024" viewBox="-4 -4 40 40" role="img" aria-label="CPSea2 logo">\n<title>CPSea2</title>\n${background}\n<defs><mask id="mark" maskUnits="userSpaceOnUse" x="-4" y="-4" width="40" height="40"><rect x="-4" y="-4" width="40" height="40" fill="black"/><g fill="black" stroke="white" stroke-width="2.5">${artwork}</g></mask></defs><rect x="-4" y="-4" width="40" height="40" fill="#218572" mask="url(#mark)"/>\n</svg>\n`;
    await writeFile(`${folder}/${name}.svg`, svg);
    await page.setContent(
      `<html><head><style>html,body{margin:0;background:transparent}svg{display:block}</style></head><body>${svg}</body></html>`,
    );
    await page.screenshot({
      path: `${folder}/${name}.png`,
      omitBackground: true,
    });
    console.log(`${folder}/${name}.png (1024 × 1024)`);
  }
} finally {
  await browser.close();
}
