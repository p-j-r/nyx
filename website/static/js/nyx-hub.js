(() => {
  "use strict";

  const SLIDE_DURATION_MS = 6000;
  const reducedMotionQuery = window.matchMedia
    ? window.matchMedia("(prefers-reduced-motion: reduce)")
    : { matches: false };

  // ---------------------------------------------------------------------------
  // Theme Toggle
  // ---------------------------------------------------------------------------
  function initThemeToggle() {
    const btn = document.querySelector("[data-theme-toggle]");
    if (!btn) return;

    const darkMedia = window.matchMedia
      ? window.matchMedia("(prefers-color-scheme: dark)")
      : null;

    const systemTheme = () => (darkMedia && darkMedia.matches ? "dark" : "light");

    const getSavedTheme = () => {
      try {
        const saved = localStorage.getItem("nyx-theme");
        return saved === "dark" || saved === "light" ? saved : null;
      } catch (_) {
        return null;
      }
    };

    const effectiveTheme = () => {
      const attr = document.documentElement.getAttribute("data-theme");
      if (attr === "dark" || attr === "light") return attr;
      return systemTheme();
    };

    const syncBtn = (theme) => {
      const isDark = theme === "dark";
      btn.setAttribute("aria-pressed", String(isDark));
      const label = btn.querySelector("[data-theme-label]");
      if (label) {
        label.textContent = isDark ? "Dark" : "Light";
      }
      btn.title = isDark ? "Switch to light theme" : "Switch to dark theme";
    };

    const applyStored = (saved) => {
      if (saved === "dark" || saved === "light") {
        document.documentElement.setAttribute("data-theme", saved);
      } else {
        document.documentElement.removeAttribute("data-theme");
      }
      syncBtn(effectiveTheme());
    };

    syncBtn(effectiveTheme());

    btn.addEventListener("click", () => {
      const next = effectiveTheme() === "dark" ? "light" : "dark";
      if (next === systemTheme()) {
        document.documentElement.removeAttribute("data-theme");
        try {
          localStorage.removeItem("nyx-theme");
        } catch (_) {
          // Ignore storage restrictions
        }
      } else {
        document.documentElement.setAttribute("data-theme", next);
        try {
          localStorage.setItem("nyx-theme", next);
        } catch (_) {
          // Ignore storage restrictions
        }
      }
      syncBtn(next);
    });

    if (darkMedia) {
      const onSystemChange = () => {
        if (!getSavedTheme()) {
          document.documentElement.removeAttribute("data-theme");
          syncBtn(systemTheme());
        }
      };
      if (typeof darkMedia.addEventListener === "function") {
        darkMedia.addEventListener("change", onSystemChange);
      } else if (typeof darkMedia.addListener === "function") {
        darkMedia.addListener(onSystemChange);
      }
    }

    window.addEventListener("storage", (ev) => {
      if (ev.key === "nyx-theme" || ev.key === null) {
        applyStored(getSavedTheme());
      }
    });
  }

  // ---------------------------------------------------------------------------
  // Mobile Header Navigation
  // ---------------------------------------------------------------------------
  function initMobileNav() {
    const toggle = document.querySelector("[data-nav-toggle]");
    const menu = document.querySelector("[data-nav-menu]");
    if (!toggle || !menu) return;

    const desktopMedia = window.matchMedia
      ? window.matchMedia("(min-width: 921px)")
      : null;

    if ("popover" in HTMLElement.prototype && typeof menu.hidePopover === "function") {
      menu.querySelectorAll(".nav-link").forEach((link) => {
        link.addEventListener("click", () => {
          if (menu.matches(":popover-open")) {
            menu.hidePopover();
          }
        });
      });

      if (desktopMedia) {
        const closeOnDesktop = (ev) => {
          if (ev.matches && menu.matches(":popover-open")) {
            menu.hidePopover();
          }
        };
        if (typeof desktopMedia.addEventListener === "function") {
          desktopMedia.addEventListener("change", closeOnDesktop);
        } else if (typeof desktopMedia.addListener === "function") {
          desktopMedia.addListener(closeOnDesktop);
        }
      }
      return;
    }

    // Legacy fallback when Popover API is unavailable
    toggle.setAttribute("aria-expanded", "false");
    const setOpen = (open) => {
      menu.classList.toggle("is-open", open);
      toggle.setAttribute("aria-expanded", String(open));
    };

    toggle.addEventListener("click", () => {
      setOpen(!menu.classList.contains("is-open"));
    });

    document.addEventListener("keydown", (ev) => {
      if (ev.key === "Escape" && menu.classList.contains("is-open")) {
        setOpen(false);
        toggle.focus();
      }
    });

    document.addEventListener("click", (ev) => {
      if (!menu.classList.contains("is-open")) return;
      if (!menu.contains(ev.target) && !toggle.contains(ev.target)) {
        setOpen(false);
      }
    });
  }

  // ---------------------------------------------------------------------------
  // Accessible Mobile Sidenotes
  // ---------------------------------------------------------------------------
  function initSidenotes() {
    document.querySelectorAll(".sn-wrap").forEach((wrap) => {
      const checkbox = wrap.querySelector(".sn-toggle");
      const label = wrap.querySelector(".sn-number");
      if (!checkbox || !label) return;

      const sync = () => {
        label.setAttribute("aria-expanded", String(checkbox.checked));
      };

      checkbox.addEventListener("change", sync);
      label.addEventListener("keydown", (ev) => {
        if (ev.key === "Enter" || ev.key === " ") {
          ev.preventDefault();
          checkbox.checked = !checkbox.checked;
          sync();
        }
      });
      sync();
    });
  }

  // ---------------------------------------------------------------------------
  // Copy-to-Clipboard
  // ---------------------------------------------------------------------------
  async function copyText(text) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      await navigator.clipboard.writeText(text);
      return;
    }
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.setAttribute("readonly", "");
    ta.style.position = "fixed";
    ta.style.opacity = "0";
    document.body.appendChild(ta);
    ta.select();
    document.execCommand("copy");
    document.body.removeChild(ta);
  }

  function initCopyButtons() {
    document.addEventListener("click", async (ev) => {
      const btn = ev.target.closest("[data-copy-btn]");
      if (!btn) return;

      let text = btn.getAttribute("data-copy-text") || "";
      if (!text) {
        const targetSel = btn.getAttribute("data-copy-target");
        const target = targetSel ? document.querySelector(targetSel) : null;
        text = target ? target.textContent.trim() : "";
      }
      if (!text) return;

      try {
        await copyText(text);
        const orig = btn.getAttribute("data-orig-label") || btn.textContent;
        btn.setAttribute("data-orig-label", orig);
        btn.textContent = "Copied ✓";
        btn.classList.add("is-copied");
        window.clearTimeout(btn._copyTimer);
        btn._copyTimer = window.setTimeout(() => {
          btn.textContent = orig;
          btn.classList.remove("is-copied");
        }, 1800);
      } catch (_) {
        // Ignore clipboard errors in restricted environments
      }
    });
  }

  // ---------------------------------------------------------------------------
  // <nyx-slideshow> Custom Element (Hero PLATE 01)
  // ---------------------------------------------------------------------------
  class NyxSlideshow extends HTMLElement {
    connectedCallback() {
      if (this._initialized) return;
      this._initialized = true;

      this.slides = Array.from(this.querySelectorAll("[data-slide]"));
      this.segments = Array.from(this.querySelectorAll("[data-slide-dot]"));
      this.stage = this.querySelector("[data-slide-stage]");
      this.rootBox = this.querySelector(".plate-slideshow");
      this.prevBtn = this.querySelector("[data-slide-prev]");
      this.nextBtn = this.querySelector("[data-slide-next]");
      this.toggleBtn = this.querySelector("[data-slide-toggle]");
      this.counterEl = this.querySelector("[data-slide-counter]");

      this.hudPlateId = this.querySelector("[data-hud-plate-id]");
      this.hudBadge = this.querySelector("[data-hud-badge]");
      this.captionTitle = this.querySelector("[data-caption-title]");
      this.captionText = this.querySelector("[data-caption-text]");

      this.logPlateId = this.querySelector("[data-log-plate-id]");
      this.logCmd = this.querySelector("[data-log-cmd]");
      this.logCopy = this.querySelector("[data-log-copy]");
      this.logMetrics = this.querySelector("[data-log-metrics]");
      this.logStdout = this.querySelector("[data-log-stdout]");
      this.announceEl = this.querySelector("[data-slide-announce]");

      if (this.slides.length === 0) return;

      this.index = 0;
      this.manualPaused = Boolean(reducedMotionQuery.matches);
      this.hoverPaused = false;
      this.focusPaused = false;
      this.hiddenPaused = document.visibilityState === "hidden";
      this._timer = null;

      this.bindEvents();
      this.render(0, true, false);
      this.syncTimer();
    }

    disconnectedCallback() {
      this.clearTimer();
      if (this._onVisChange) {
        document.removeEventListener("visibilitychange", this._onVisChange);
      }
    }

    isPaused() {
      return this.manualPaused || this.hoverPaused || this.focusPaused || this.hiddenPaused;
    }

    clearTimer() {
      if (this._timer !== null) {
        window.clearTimeout(this._timer);
        this._timer = null;
      }
    }

    syncTimer() {
      this.clearTimer();
      const paused = this.isPaused();
      if (this.rootBox) {
        this.rootBox.classList.toggle("is-paused", paused);
      }
      if (this.toggleBtn) {
        this.toggleBtn.setAttribute("aria-pressed", String(this.manualPaused));
        this.toggleBtn.textContent = this.manualPaused ? "Paused" : "Auto · 6s";
      }
      if (!paused && this.slides.length > 1) {
        this._timer = window.setTimeout(() => this.next(false), SLIDE_DURATION_MS);
      }
    }

    goTo(nextIdx, announce = false) {
      const n = this.slides.length;
      const wrapped = ((nextIdx % n) + n) % n;
      this.index = wrapped;
      this.render(wrapped, true, announce);
      this.syncTimer();
    }

    next(announce = false) {
      this.goTo(this.index + 1, announce);
    }

    prev(announce = false) {
      this.goTo(this.index - 1, announce);
    }

    render(idx, restartAnim, announce = false) {
      const total = this.slides.length;
      const active = this.slides[idx];

      this.slides.forEach((slide, i) => {
        if (i === idx) {
          slide.removeAttribute("hidden");
        } else {
          slide.setAttribute("hidden", "");
        }
      });

      this.segments.forEach((seg, i) => {
        seg.classList.remove("is-active", "is-done");
        seg.setAttribute("aria-current", i === idx ? "true" : "false");
        if (i < idx) {
          seg.classList.add("is-done");
        } else if (i === idx) {
          if (restartAnim) {
            void seg.offsetWidth;
          }
          seg.classList.add("is-active");
        }
      });

      if (this.counterEl) {
        const cur = String(idx + 1).padStart(2, "0");
        const max = String(total).padStart(2, "0");
        this.counterEl.textContent = `${cur} / ${max}`;
      }

      const jsonScript = active.querySelector("script[data-slide-json]");
      let payload = {};
      if (jsonScript) {
        try {
          payload = JSON.parse(jsonScript.textContent);
        } catch (_) {
          payload = {};
        }
      }

      const plateId = payload.plate_id || active.getAttribute("data-plate-id") || "";
      const badge = payload.badge || active.getAttribute("data-badge") || "";
      const title = payload.title || active.getAttribute("data-title") || "";
      const caption = payload.caption || active.getAttribute("data-caption") || "";
      const command = payload.command || active.getAttribute("data-command") || "";
      const metrics = payload.metrics || active.getAttribute("data-metrics") || "";
      const lines = Array.isArray(payload.solver_log) ? payload.solver_log : [];

      if (this.hudPlateId) this.hudPlateId.textContent = plateId;
      if (this.hudBadge) this.hudBadge.textContent = badge;
      if (this.captionTitle) this.captionTitle.textContent = title;
      if (this.captionText) this.captionText.textContent = caption;

      if (this.logPlateId) this.logPlateId.textContent = plateId;
      if (this.logCmd) this.logCmd.textContent = command;
      if (this.logCopy) this.logCopy.setAttribute("data-copy-text", command);
      if (this.logMetrics) {
        this.logMetrics.textContent = metrics;
        this.logMetrics.hidden = !metrics;
      }
      if (this.logStdout) {
        this.logStdout.textContent = lines.join("\n");
      }
      if (announce && this.announceEl) {
        this.announceEl.textContent = `Slide ${idx + 1} of ${total}: ${title}`;
      }
    }

    bindEvents() {
      if (this.stage) {
        this.stage.addEventListener("click", () => this.next(true));
        this.stage.addEventListener("keydown", (ev) => {
          if (ev.key === "Enter" || ev.key === " ") {
            ev.preventDefault();
            this.next(true);
          }
        });
      }

      if (this.prevBtn) {
        this.prevBtn.addEventListener("click", () => this.prev(true));
      }
      if (this.nextBtn) {
        this.nextBtn.addEventListener("click", () => this.next(true));
      }
      if (this.toggleBtn) {
        this.toggleBtn.addEventListener("click", () => {
          this.manualPaused = !this.manualPaused;
          this.syncTimer();
        });
      }

      this.segments.forEach((seg, i) => {
        seg.addEventListener("click", () => this.goTo(i, true));
      });

      this.addEventListener("keydown", (ev) => {
        if (ev.key === "ArrowLeft") {
          ev.preventDefault();
          this.prev(true);
        } else if (ev.key === "ArrowRight") {
          ev.preventDefault();
          this.next(true);
        }
      });

      this.addEventListener("mouseenter", () => {
        this.hoverPaused = true;
        this.syncTimer();
      });
      this.addEventListener("mouseleave", () => {
        this.hoverPaused = false;
        this.syncTimer();
      });
      this.addEventListener("focusin", () => {
        this.focusPaused = true;
        this.syncTimer();
      });
      this.addEventListener("focusout", (ev) => {
        if (!this.contains(ev.relatedTarget)) {
          this.focusPaused = false;
          this.syncTimer();
        }
      });

      this._onVisChange = () => {
        this.hiddenPaused = document.visibilityState === "hidden";
        this.syncTimer();
      };
      document.addEventListener("visibilitychange", this._onVisChange);
    }
  }

  if (window.customElements && !window.customElements.get("nyx-slideshow")) {
    window.customElements.define("nyx-slideshow", NyxSlideshow);
  }

  // ---------------------------------------------------------------------------
  // Live Filters & Search (Specimens, Materials, Benchmarks, API)
  // ---------------------------------------------------------------------------
  function initFilters() {
    const roots = document.querySelectorAll("[data-filter-root]");
    roots.forEach((root) => {
      const items = Array.from(root.querySelectorAll("[data-filter-item]"));
      const buttons = Array.from(root.querySelectorAll("[data-filter-btn]"));
      const searchInput = root.querySelector("[data-filter-search]");
      const countEl = root.querySelector("[data-filter-count]");
      const emptyEl = root.querySelector("[data-filter-empty]");

      const activeGroups = {};
      buttons.forEach((btn) => {
        const group = btn.getAttribute("data-filter-group") || "category";
        if (btn.getAttribute("aria-pressed") === "true") {
          activeGroups[group] = btn.getAttribute("data-filter-value") || "all";
        } else if (!(group in activeGroups)) {
          activeGroups[group] = "all";
        }
      });

      const apply = () => {
        const query = searchInput ? searchInput.value.trim().toLowerCase() : "";
        let visible = 0;

        items.forEach((item) => {
          let match = true;

          for (const [group, selected] of Object.entries(activeGroups)) {
            if (!selected || selected === "all") continue;
            const rawAttr = (item.getAttribute(`data-${group}`) || "").toLowerCase();
            const tokens = rawAttr.split(/[\s,|]+/).filter(Boolean);
            if (!tokens.includes(selected.toLowerCase()) && rawAttr !== selected.toLowerCase()) {
              match = false;
              break;
            }
          }

          if (match && query) {
            const haystack = (item.getAttribute("data-search") || item.textContent || "").toLowerCase();
            if (!haystack.includes(query)) {
              match = false;
            }
          }

          item.hidden = !match;
          if (match) visible += 1;
        });

        if (countEl) {
          countEl.textContent = `${visible} / ${items.length}`;
        }
        if (emptyEl) {
          emptyEl.hidden = visible > 0;
        }
      };

      buttons.forEach((btn) => {
        btn.addEventListener("click", () => {
          const group = btn.getAttribute("data-filter-group") || "category";
          const val = btn.getAttribute("data-filter-value") || "all";
          activeGroups[group] = val;

          buttons
            .filter((b) => (b.getAttribute("data-filter-group") || "category") === group)
            .forEach((b) => {
              b.setAttribute("aria-pressed", String(b === btn));
            });

          apply();
        });
      });

      if (searchInput) {
        searchInput.addEventListener("input", apply);
      }

      apply();
    });

    // Global "/" search shortcut
    document.addEventListener("keydown", (ev) => {
      if (ev.key !== "/" || ev.metaKey || ev.ctrlKey || ev.altKey) return;
      const tag = (ev.target && ev.target.tagName || "").toLowerCase();
      if (tag === "input" || tag === "textarea" || tag === "select") return;
      const searchInput = document.querySelector("[data-filter-search]");
      if (searchInput) {
        ev.preventDefault();
        searchInput.focus();
      }
    });
  }

  // ---------------------------------------------------------------------------
  // Expandable Details / Accordion Rows
  // ---------------------------------------------------------------------------
  function initExpanders() {
    document.addEventListener("click", (ev) => {
      const btn = ev.target.closest("[data-expand-btn]");
      if (!btn) return;
      const targetId = btn.getAttribute("aria-controls") || btn.getAttribute("data-expand-target");
      if (!targetId) return;
      const panel = document.getElementById(targetId);
      if (!panel) return;
      const expanded = btn.getAttribute("aria-expanded") === "true";
      btn.setAttribute("aria-expanded", String(!expanded));
      panel.hidden = expanded;
    });
  }

  // ---------------------------------------------------------------------------
  // Platform Tabs (Install Page)
  // ---------------------------------------------------------------------------
  function initTabs() {
    document.querySelectorAll("[data-tabs]").forEach((root) => {
      const tabs = Array.from(root.querySelectorAll("[role='tab']"));
      const panels = Array.from(root.querySelectorAll("[role='tabpanel']"));
      if (tabs.length === 0) return;

      const activate = (idx) => {
        tabs.forEach((tab, i) => {
          const active = i === idx;
          tab.setAttribute("aria-selected", String(active));
          tab.setAttribute("tabindex", active ? "0" : "-1");
          if (panels[i]) {
            if (active) {
              panels[i].removeAttribute("hidden");
            } else {
              panels[i].setAttribute("hidden", "until-found");
            }
          }
        });
      };

      panels.forEach((panel, i) => {
        panel.addEventListener("beforematch", () => {
          activate(i);
        });
      });

      tabs.forEach((tab, i) => {
        tab.addEventListener("click", () => activate(i));
        tab.addEventListener("keydown", (ev) => {
          if (ev.key === "ArrowRight") {
            ev.preventDefault();
            const next = (i + 1) % tabs.length;
            activate(next);
            tabs[next].focus();
          } else if (ev.key === "ArrowLeft") {
            ev.preventDefault();
            const prev = (i - 1 + tabs.length) % tabs.length;
            activate(prev);
            tabs[prev].focus();
          } else if (ev.key === "Home") {
            ev.preventDefault();
            activate(0);
            tabs[0].focus();
          } else if (ev.key === "End") {
            ev.preventDefault();
            const last = tabs.length - 1;
            activate(last);
            tabs[last].focus();
          }
        });
      });
    });
  }

  // ---------------------------------------------------------------------------
  // Progressive Release Download Sync (GitHub Releases API)
  // ---------------------------------------------------------------------------
  async function initReleaseDownloads() {
    const assetLinks = Array.from(document.querySelectorAll("[data-release-asset]"));
    if (assetLinks.length === 0) return;

    try {
      const resp = await fetch("https://api.github.com/repos/p-j-r/nyx/releases?per_page=1", {
        headers: { Accept: "application/vnd.github+json" },
      });
      if (!resp.ok) return;
      const releases = await resp.json();
      const rel = Array.isArray(releases) ? releases[0] : null;
      if (!rel || !Array.isArray(rel.assets)) return;

      if (rel.tag_name) {
        document.querySelectorAll("[data-release-tag]").forEach((el) => {
          el.textContent = rel.tag_name;
        });
      }
      if (rel.html_url) {
        document.querySelectorAll("[data-release-page]").forEach((el) => {
          el.setAttribute("href", rel.html_url);
        });
      }

      assetLinks.forEach((link) => {
        const pattern = link.getAttribute("data-release-asset");
        if (!pattern) return;
        const re = new RegExp(pattern);
        const match = rel.assets.find((a) => a && typeof a.name === "string" && re.test(a.name));
        if (!match || !match.browser_download_url) return;

        link.setAttribute("href", match.browser_download_url);
        const sizeEl = link.querySelector("[data-asset-size]");
        if (sizeEl && typeof match.size === "number" && match.size > 0) {
          sizeEl.textContent = `${(match.size / (1024 * 1024)).toFixed(1)} MB`;
        }
      });
    } catch (_) {
      // Static v0.2.0 download URLs stay active if offline or rate-limited
    }
  }

  // ---------------------------------------------------------------------------
  // Keyboard-Accessible Scrollable Regions (Code, Equations, Data Tables)
  // ---------------------------------------------------------------------------
  function initScrollableRegions() {
    document.querySelectorAll("pre, .katex-display, .table-wrap").forEach((el) => {
      if (!el.hasAttribute("tabindex")) {
        el.setAttribute("tabindex", "0");
      }
      if (el.tagName === "PRE" && !el.hasAttribute("aria-label") && !el.hasAttribute("aria-labelledby")) {
        el.setAttribute("aria-label", "Code block");
      }
    });
  }

  // ---------------------------------------------------------------------------
  // Boot
  // ---------------------------------------------------------------------------
  document.addEventListener("DOMContentLoaded", () => {
    initThemeToggle();
    initMobileNav();
    initSidenotes();
    initCopyButtons();
    initFilters();
    initExpanders();
    initTabs();
    initScrollableRegions();
    initReleaseDownloads();
  });
  window.addEventListener("load", initScrollableRegions);
})();
