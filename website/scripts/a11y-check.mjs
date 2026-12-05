import http from "node:http";
import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";

const require = createRequire(import.meta.url);

function loadDeps() {
  const resolveFrom = [process.cwd(), ...((process.env.NODE_PATH || "").split(path.delimiter).filter(Boolean))];
  let chromium;
  let axeSource;
  for (const dir of resolveFrom) {
    try {
      const pw = require(require.resolve("playwright-core", { paths: [dir] }));
      chromium = pw.chromium;
      const axePath = require.resolve("axe-core/axe.min.js", { paths: [dir] });
      axeSource = fs.readFileSync(axePath, "utf8");
      break;
    } catch (_) {
      // Try next search root
    }
  }
  if (!chromium || !axeSource) {
    throw new Error("Could not resolve playwright-core and axe-core (set NODE_PATH or install in /tmp/nyx-a11y).");
  }
  return { chromium, axeSource };
}

function parseArgs(argv) {
  let publicDir = path.resolve("website/public");
  let port = 4173;
  let offline = false;

  for (let i = 0; i < argv.length; i += 1) {
    const a = argv[i];
    if (a === "--port" && argv[i + 1]) {
      port = Number(argv[i + 1]);
      i += 1;
    } else if (a === "--offline") {
      offline = true;
    } else if (!a.startsWith("-")) {
      publicDir = path.resolve(a);
    }
  }
  return { publicDir, port, offline };
}

function collectHtmlRoutes(rootDir) {
  const routes = [];
  function walk(dir) {
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
      const full = path.join(dir, entry.name);
      if (entry.isDirectory()) {
        walk(full);
      } else if (entry.isFile() && entry.name.endsWith(".html")) {
        const rel = path.relative(rootDir, full).split(path.sep).join("/");
        if (rel.startsWith("figures/interactive/")) {
          continue;
        }
        if (rel === "index.html") {
          routes.push("/");
        } else if (rel.endsWith("/index.html")) {
          routes.push("/" + rel.slice(0, -"index.html".length));
        } else {
          routes.push("/" + rel);
        }
      }
    }
  }
  walk(rootDir);
  return routes.sort();
}

const MIME = {
  ".html": "text/html; charset=utf-8",
  ".css": "text/css; charset=utf-8",
  ".js": "application/javascript; charset=utf-8",
  ".json": "application/json; charset=utf-8",
  ".xml": "application/xml; charset=utf-8",
  ".png": "image/png",
  ".webp": "image/webp",
  ".svg": "image/svg+xml",
  ".ico": "image/x-icon",
  ".woff2": "font/woff2",
};

function startStaticServer(rootDir, port) {
  return new Promise((resolve) => {
    const server = http.createServer((req, res) => {
      const cleanUrl = (req.url || "/").split("?")[0];
      let rel = decodeURIComponent(cleanUrl).replace(/^\/+/, "");
      let filePath = path.join(rootDir, rel);
      if (fs.existsSync(filePath) && fs.statSync(filePath).isDirectory()) {
        filePath = path.join(filePath, "index.html");
      }
      if (!fs.existsSync(filePath) || !filePath.startsWith(rootDir)) {
        res.statusCode = 404;
        res.end("Not found");
        return;
      }
      const ext = path.extname(filePath).toLowerCase();
      res.setHeader("Content-Type", MIME[ext] || "application/octet-stream");
      fs.createReadStream(filePath).pipe(res);
    });
    server.listen(port, "127.0.0.1", () => resolve(server));
  });
}

function findChromeExecutable() {
  const candidates = [
    process.env.CHROME_PATH,
    "/usr/bin/google-chrome",
    "/usr/bin/chromium",
    "/usr/bin/chromium-browser",
  ].filter(Boolean);
  for (const p of candidates) {
    if (fs.existsSync(p)) return p;
  }
  return undefined;
}

const MOBILE_ROUTES = new Set([
  "/",
  "/tutorials/",
  "/tutorials/01-geometry-and-domains/",
  "/tutorials/optomechanical-crystal-safavi-naeini-2010/",
  "/notes/06-two-linear-algebra-stacks-and-what-survived/",
  "/install/",
  "/benchmarks/",
  "/benchmarks/squadds-electrostatics-capacitance/",
  "/benchmarks/squadds-em-cryogenic-hardware/",
  "/benchmarks/convergence-determinism-audit/",
  "/benchmarks/multiphysics-vv20-suites/",
  "/materials/",
  "/notes/",
  "/api/",
  "/accessibility/",
]);

async function main() {
  const { publicDir, port, offline } = parseArgs(process.argv.slice(2));
  if (!fs.existsSync(publicDir)) {
    throw new Error(`Public directory not found: ${publicDir}`);
  }

  const { chromium, axeSource } = loadDeps();
  const routes = collectHtmlRoutes(publicDir);
  if (routes.length === 0) {
    throw new Error(`No HTML routes found under ${publicDir}`);
  }

  const server = await startStaticServer(publicDir, port);
  const executablePath = findChromeExecutable();
  const browser = await chromium.launch({
    headless: true,
    ...(executablePath ? { executablePath } : {}),
    args: ["--no-sandbox", "--disable-dev-shm-usage"],
  });

  const failures = [];
  let checksRun = 0;

  try {
    for (const theme of ["light", "dark"]) {
      const context = await browser.newContext({ viewport: { width: 1440, height: 900 } });
      await context.addInitScript((t) => {
        try {
          localStorage.setItem("nyx-theme", t);
        } catch (_) {}
      }, theme);
      const page = await context.newPage();

      for (const route of routes) {
        checksRun += 1;
        const url = `http://127.0.0.1:${port}${route}`;
        await page.goto(url, { waitUntil: "domcontentloaded", timeout: 30000 });
        await page.waitForLoadState("networkidle", { timeout: 10000 }).catch(() => {});
        await page.evaluate((t) => {
          document.documentElement.setAttribute("data-theme", t);
        }, theme);
        await page.waitForTimeout(150);

        await page.addScriptTag({ content: axeSource });
        const axeResults = await page.evaluate(async () => {
          return await window.axe.run(document, {
            iframes: false,
            runOnly: {
              type: "tag",
              values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "wcag22aa"],
            },
          });
        });

        const untitledIframes = await page.evaluate(() => {
          return Array.from(document.querySelectorAll("iframe"))
            .filter((el) => !(el.getAttribute("title") || "").trim())
            .map((el) => el.getAttribute("src") || "(no src)");
        });
        if (untitledIframes.length > 0) {
          failures.push(`[${theme}] ${route} iframe missing non-empty title: ${untitledIframes.join(", ")}`);
        }

        if (axeResults.violations.length > 0) {
          for (const v of axeResults.violations) {
            const targets = v.nodes.slice(0, 4).map((n) => n.target.join(" ")).join(" | ");
            failures.push(`[${theme}] ${route} axe:${v.id} (${v.impact}): ${v.help} -> ${targets}`);
          }
        }

        const hiddenFocusable = await page.evaluate(() => {
          const hits = [];
          document.querySelectorAll('[aria-hidden="true"]').forEach((root) => {
            const sel = [
              'a[href]:not([tabindex="-1"])',
              'button:not([disabled]):not([tabindex="-1"])',
              'input:not([disabled]):not([type="hidden"]):not([tabindex="-1"])',
              'select:not([disabled]):not([tabindex="-1"])',
              'textarea:not([disabled]):not([tabindex="-1"])',
              '[tabindex]:not([tabindex="-1"])',
            ].join(",");
            root.querySelectorAll(sel).forEach((el) => {
              hits.push(el.tagName + (el.id ? "#" + el.id : "") + (el.className ? "." + String(el.className).trim().split(/\s+/).join(".") : ""));
            });
          });
          return hits;
        });

        if (hiddenFocusable.length > 0) {
          failures.push(`[${theme}] ${route} focusable inside aria-hidden: ${hiddenFocusable.join(", ")}`);
        }

        if (!offline) {
          const mathStats = await page.evaluate(() => {
            const katexNodes = document.querySelectorAll(".katex");
            const katexErrors = document.querySelectorAll(".katex-error").length;
            const mathMlNodes = document.querySelectorAll(".katex .katex-mathml math").length;
            const unhiddenVisual = Array.from(document.querySelectorAll(".katex .katex-html"))
              .filter((el) => el.getAttribute("aria-hidden") !== "true").length;
            return { katexCount: katexNodes.length, katexErrors, mathMlNodes, unhiddenVisual };
          });
          if (mathStats.katexErrors > 0) {
            failures.push(`[${theme}] ${route} katex-error count=${mathStats.katexErrors}`);
          }
          if (mathStats.katexCount > 0 && mathStats.mathMlNodes < mathStats.katexCount) {
            failures.push(`[${theme}] ${route} katex missing <math> MathML (${mathStats.mathMlNodes}/${mathStats.katexCount})`);
          }
          if (mathStats.unhiddenVisual > 0) {
            failures.push(`[${theme}] ${route} katex-html missing aria-hidden="true" (${mathStats.unhiddenVisual})`);
          }
        }
      }
      await context.close();
    }

    // Mobile reflow check at 390x844
    const mobileCtx = await browser.newContext({ viewport: { width: 390, height: 844 } });
    const mobilePage = await mobileCtx.newPage();
    for (const route of routes.filter((r) => MOBILE_ROUTES.has(r))) {
      await mobilePage.goto(`http://127.0.0.1:${port}${route}`, { waitUntil: "domcontentloaded", timeout: 30000 });
      await mobilePage.waitForTimeout(100);
      const overflow = await mobilePage.evaluate(() => ({
        scrollWidth: document.documentElement.scrollWidth,
        innerWidth: window.innerWidth,
      }));
      if (overflow.scrollWidth > 395 || overflow.innerWidth > 395 || overflow.scrollWidth > overflow.innerWidth + 1) {
        failures.push(`[mobile 390x844] ${route} horizontal overflow: scrollWidth=${overflow.scrollWidth}, innerWidth=${overflow.innerWidth}`);
      }
    }
    await mobileCtx.close();
  } finally {
    await browser.close();
    server.close();
  }

  console.log(`a11y-check: routes=${routes.length}, theme_passes=${checksRun}, failures=${failures.length}`);
  if (failures.length > 0) {
    for (const f of failures) {
      console.error(`  FAIL: ${f}`);
    }
    process.exit(1);
  }
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
