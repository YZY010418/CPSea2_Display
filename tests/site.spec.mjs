import { test, expect } from "@playwright/test";
async function ready(page, key) {
  await page.locator(`#${key}-viewer`).scrollIntoViewIfNeeded();
  await expect(page.locator(`#${key}-viewer`)).toHaveAttribute(
    "data-ready",
    "true",
  );
  await expect(page.locator(`#${key}-status`)).toBeHidden();
}
test("real structures load and selectors preserve correct atom counts", async ({
  page,
}) => {
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  await page.goto("/");
  await ready(page, "base");
  const previous = await (
    await page.request.get("/assets/data/previous.json")
  ).json();
  for (let i = 0; i < previous.length; i++) {
    await page.selectOption("#previous-sample", String(i));
    await ready(page, "previous");
    await expect(page.locator("#previous-viewer")).toHaveAttribute(
      "data-sample",
      previous[i].id,
    );
    await expect(page.locator("#previous-viewer")).toHaveAttribute(
      "data-atoms",
      String(previous[i].atomCount),
    );
  }
  const base = await (
    await page.request.get("/assets/data/cpbase.json")
  ).json();
  for (let c = 0; c < base.clusters.length; c++) {
    await page.selectOption("#base-cluster", String(c));
    for (let g = 0; g < base.clusters[c].groups.length; g++) {
      await page.selectOption("#base-group", String(g));
      const group = base.clusters[c].groups[g];
      for (let n = 0; n < group.complexes.length; n++) {
        await page.selectOption("#base-complex", String(n));
        await ready(page, "base");
        await expect(page.locator("#base-viewer")).toHaveAttribute(
          "data-sample",
          group.complexes[n].id,
        );
        await expect(page.locator("#base-viewer")).toHaveAttribute(
          "data-atoms",
          String(group.complexes[n].atomCount),
        );
        await expect(page.locator("#base-meta")).toContainText(
          `${(group.complexes[n].rbsa * 100).toFixed(1)}%`,
        );
      }
    }
  }
  const caps = await (await page.request.get("/assets/data/cpcap.json")).json();
  for (const cap of caps) {
    await page.locator(`#cap-types button[data-id="${cap.id}"]`).click();
    for (let i = 0; i < cap.conformers.length; i++) {
      await page.selectOption("#cap-conformer", String(i));
      await ready(page, "cap");
      await expect(page.locator("#cap-viewer")).toHaveAttribute(
        "data-atoms",
        String(cap.conformers[i].atomCount),
      );
    }
  }
  const merged = await (
    await page.request.get("/assets/data/merged.json")
  ).json();
  for (let i = 0; i < merged.length; i++) {
    await page.selectOption("#merged-sample", String(i));
    await ready(page, "merged");
    await expect(page.locator("#merged-viewer")).toHaveAttribute(
      "data-atoms",
      String(merged[i].atomCount),
    );
  }
  await page.locator("#merged-receptor").uncheck();
  await page.locator('[data-view="merged"] [data-action="focus"]').click();
  await page.locator('[data-view="merged"] [data-action="reset"]').click();
  await page.locator('[data-view="merged"] [data-action="spin"]').click();
  await expect(
    page.locator('[data-view="merged"] [data-action="spin"]'),
  ).toHaveAttribute("aria-pressed", "true");
  await page.locator('[data-view="merged"] [data-action="spin"]').click();
  expect(errors).toEqual([]);
});
test("mobile layout and gestures, downloads, loading failure", async ({
  browser,
}) => {
  const context = await browser.newContext({
    viewport: { width: 390, height: 844 },
    isMobile: true,
    hasTouch: true,
    deviceScaleFactor: 2,
  });
  const page = await context.newPage();
  await page.goto("/");
  for (const key of ["previous", "base", "cap", "merged"]) {
    await ready(page, key);
    expect(
      await page.evaluate(
        () => document.documentElement.scrollWidth <= window.innerWidth,
      ),
    ).toBe(true);
    const file = await page.locator(`#${key}-download`).getAttribute("href");
    expect((await page.request.get("/" + file)).ok()).toBe(true);
  }
  await page.screenshot({ path: "test-results/mobile-merged.png" });
  await page.locator("#top").scrollIntoViewIfNeeded();
  await page.screenshot({ path: "test-results/mobile-top.png" });
  await context.close();
  const failure = await browser.newPage();
  await failure.route("**/assets/structures/cpbase/*.pdb", (route) =>
    route.fulfill({ status: 503, body: "Unavailable" }),
  );
  await failure.goto("/");
  await failure.locator("#base-viewer").scrollIntoViewIfNeeded();
  await expect(failure.locator("#base-status")).toContainText("503");
  await failure.close();
});
test("desktop view and native interaction", async ({ page }) => {
  await page.setViewportSize({ width: 1440, height: 1080 });
  await page.goto("/");
  await ready(page, "base");
  const canvas = page.locator("#base-viewer canvas");
  const box = await canvas.boundingBox();
  const before = await canvas.screenshot();
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  await page.mouse.down();
  await page.mouse.move(
    box.x + box.width / 2 + 80,
    box.y + box.height / 2 + 35,
    { steps: 12 },
  );
  await page.mouse.up();
  const after = await canvas.screenshot();
  expect(before.equals(after)).toBe(false);
  await page.locator('[data-view="base"] [data-action="zoom-in"]').click();
  await page.locator('[data-view="base"] [data-action="reset"]').click();
  await page.screenshot({
    path: "test-results/desktop-base.png",
    fullPage: false,
  });
  await ready(page, "cap");
  await page.screenshot({
    path: "test-results/desktop-cap.png",
    fullPage: false,
  });
  await ready(page, "merged");
  await page.screenshot({
    path: "test-results/desktop-merged.png",
    fullPage: false,
  });
});

test("side-chain toggles preserve cartoons and respect receptor visibility", async ({
  page,
}) => {
  // Inspect render styles without exposing a debug API in the shipped page.
  await page.route("**/app.js", async (route) => {
    const response = await route.fetch();
    const source = await response.text();
    await route.fulfill({
      response,
      body: source.replace(
        "const viewers = new Map();",
        "const viewers = new Map(); window.__testViewers = viewers;",
      ),
    });
  });
  async function counts(key, chain) {
    return page.evaluate(
      ({ key, chain }) => {
        const atoms = window.__testViewers
          .get(key)
          .selectedAtoms({ chain })
          .filter((a) => !["ACE", "NME", "CAP"].includes(a.resn));
        return {
          sticks: atoms.filter((a) => a.style.stick).length,
          cartoons: atoms.filter((a) => a.style.cartoon).length,
          backboneSticks: atoms.filter(
            (a) =>
              ["N", "C", "O", "OXT"].includes(a.atom) &&
              !(a.resn === "PRO" && a.atom === "N") &&
              a.style.stick,
          ).length,
          hydrogenSticks: atoms.filter((a) => a.elem === "H" && a.style.stick)
            .length,
        };
      },
      { key, chain },
    );
  }
  await page.goto("/");
  await ready(page, "base");
  expect((await counts("base", "L")).sticks).toBe(0);
  await page.check("#base-peptide-sidechains");
  const peptide = await counts("base", "L");
  expect(peptide.sticks).toBeGreaterThan(0);
  expect(peptide.cartoons).toBeGreaterThan(0);
  expect(peptide.backboneSticks).toBe(0);
  expect((await counts("base", "R")).sticks).toBe(0);
  await page.check("#base-receptor-sidechains");
  const receptor = await counts("base", "R");
  expect(receptor.sticks).toBeGreaterThan(0);
  expect(receptor.cartoons).toBeGreaterThan(0);
  expect(receptor.backboneSticks).toBe(0);
  expect(receptor.hydrogenSticks).toBe(0);
  await page.selectOption("#base-complex", "1");
  await ready(page, "base");
  expect((await counts("base", "L")).sticks).toBeGreaterThan(0);
  expect((await counts("base", "R")).sticks).toBeGreaterThan(0);
  await page.uncheck("#base-peptide-sidechains");
  expect((await counts("base", "L")).sticks).toBe(0);
  expect((await counts("base", "R")).sticks).toBeGreaterThan(0);
  await page.uncheck("#base-receptor-sidechains");
  expect((await counts("base", "R")).sticks).toBe(0);
  await ready(page, "previous");
  await page.check("#previous-receptor-sidechains");
  expect((await counts("previous", "R")).sticks).toBeGreaterThan(0);
  expect((await counts("previous", "R")).cartoons).toBeGreaterThan(0);
  await page.uncheck("#previous-receptor");
  await expect(page.locator("#previous-receptor-sidechains")).toBeDisabled();
  expect((await counts("previous", "R")).cartoons).toBe(0);
  expect((await counts("previous", "L")).sticks).toBeGreaterThan(0);
  await page.check("#previous-receptor");
  const previous = await (
    await page.request.get("/assets/data/previous.json")
  ).json();
  for (let i = 0; i < previous.length; i++) {
    await page.selectOption("#previous-sample", String(i));
    await ready(page, "previous");
    const bonded = await page.evaluate((serials) => {
      const atoms = window.__testViewers.get("previous").selectedAtoms({});
      const [a, b] = serials.map((serial) =>
        atoms.find((atom) => atom.serial === serial),
      );
      return a.bonds.includes(b.index) && b.bonds.includes(a.index);
    }, previous[i].closureBond.serials);
    expect(bonded).toBe(true);
  }
  await ready(page, "merged");
  await page.check("#merged-receptor-sidechains");
  expect((await counts("merged", "R")).sticks).toBeGreaterThan(0);
  await page.uncheck("#merged-receptor");
  await expect(page.locator("#merged-receptor-sidechains")).toBeDisabled();
  expect((await counts("merged", "R")).sticks).toBe(0);
  expect((await counts("merged", "R")).cartoons).toBe(0);
  await page.check("#merged-receptor");
  await expect(page.locator("#merged-receptor-sidechains")).toBeEnabled();
  expect((await counts("merged", "R")).sticks).toBeGreaterThan(0);
  await page.selectOption("#merged-sample", "1");
  await ready(page, "merged");
  expect((await counts("merged", "R")).sticks).toBeGreaterThan(0);
  expect((await counts("merged", "R")).hydrogenSticks).toBe(0);
});
