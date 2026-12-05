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
        root.querySelectorAll("[data-filter-section]").forEach((sec) => {
          const secItems = Array.from(sec.querySelectorAll("[data-filter-item]"));
          sec.hidden = secItems.length > 0 && secItems.every((el) => el.hidden);
        });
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
      // Static v0.3.0 download URLs stay active if offline or rate-limited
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
  // Product Feedback Page (Client-Side #Fragment Hydration & Yakforms Integration)
  // ---------------------------------------------------------------------------
  function initFeedbackPage() {
    const root = document.querySelector("[data-feedback-root]");
    if (!root) return;

    const baseFormUrl = (root.getAttribute("data-feedback-form-url") || "").trim();
    const repoUrl = (root.getAttribute("data-repo-url") || "https://github.com/p-j-r/nyx").replace(/\/+$/, "");

    const moodBtns = Array.from(root.querySelectorAll("[data-feedback-mood]"));
    const areaBtns = Array.from(root.querySelectorAll("[data-feedback-area]"));
    const noteInput = root.querySelector("[data-feedback-note]");
    const goalInput = root.querySelector("[data-feedback-goal]");
    const frictionInput = root.querySelector("[data-feedback-friction]");
    const ctxInput = root.querySelector("[data-feedback-context]");
    const detailsEl = root.querySelector("[data-feedback-details]");
    const detailsBadge = root.querySelector("[data-feedback-details-badge]");
    const hydratedBanner = root.querySelector("[data-feedback-hydrated-banner]");
    const previewCode = root.querySelector("[data-feedback-preview]");
    const statusEl = root.querySelector("[data-feedback-status]");
    const copyBtns = Array.from(root.querySelectorAll("[data-feedback-copy], [data-feedback-copy-primary]"));
    const resetBtn = root.querySelector("[data-feedback-reset]");
    const githubLink = root.querySelector("[data-feedback-github-link]");
    const yakformsBtn = root.querySelector("[data-feedback-yakforms-btn]");
    const yakformsLinks = Array.from(root.querySelectorAll("[data-feedback-yakforms-link]"));

    const normalizeToken = (raw) =>
      String(raw || "")
        .trim()
        .toLowerCase()
        .replace(/[^a-z0-9]+/g, "_")
        .replace(/^_+|_+$/g, "");

    const matchMoodBtn = (raw) => {
      const norm = normalizeToken(raw);
      if (!norm) return null;
      return (
        moodBtns.find((b) => {
          const labelNorm = normalizeToken(b.getAttribute("data-feedback-mood"));
          const slugNorm = normalizeToken(b.getAttribute("data-mood-slug"));
          if (norm === labelNorm || norm === slugNorm) return true;
          if (norm === "friction" && slugNorm === "small_friction") return true;
          return false;
        }) || null
      );
    };

    const matchAreaBtn = (raw) => {
      const norm = normalizeToken(raw);
      if (!norm) return null;
      return (
        areaBtns.find((b) => {
          const labelNorm = normalizeToken(b.getAttribute("data-feedback-area"));
          const slugNorm = normalizeToken(b.getAttribute("data-area-slug"));
          if (norm === labelNorm || norm === slugNorm) return true;
          if ((norm === "physics" || norm === "solver") && slugNorm === "physics_solver") return true;
          if ((norm === "script" || norm === "editor" || norm === "nys") && slugNorm === "script_editor") return true;
          if ((norm === "results" || norm === "plots" || norm === "figures") && slugNorm === "results_plots") return true;
          if ((norm === "install" || norm === "mcp" || norm === "ai" || norm === "ai_mcp") && slugNorm === "install_mcp") return true;
          return false;
        }) || null
      );
    };

    const getState = () => {
      const activeMoodBtn = moodBtns.find((b) => b.getAttribute("aria-pressed") === "true");
      const mood = activeMoodBtn ? activeMoodBtn.getAttribute("data-feedback-mood") || "" : "";
      const moodSlug = activeMoodBtn ? activeMoodBtn.getAttribute("data-mood-slug") || normalizeToken(mood) : "";
      const activeAreaBtns = areaBtns.filter((b) => b.getAttribute("aria-pressed") === "true");
      const areas = activeAreaBtns.map((b) => b.getAttribute("data-feedback-area") || "");
      const areaSlugs = activeAreaBtns.map((b) => b.getAttribute("data-area-slug") || normalizeToken(b.getAttribute("data-feedback-area")));
      const note = noteInput ? noteInput.value.trim() : "";
      const goal = goalInput ? goalInput.value.trim() : "";
      const friction = frictionInput ? frictionInput.value.trim() : "";
      const ctx = ctxInput ? ctxInput.value.trim() : "";
      return { mood, moodSlug, areas, areaSlugs, note, goal, friction, ctx };
    };

    const formatMarkdown = (st) => {
      const lines = ["## nyx Product Feedback", ""];
      lines.push(`- **Mood:** ${st.mood || "_(not selected)_"}`);
      lines.push(`- **Areas:** ${st.areas.length > 0 ? st.areas.join(", ") : "_(none selected)_"}`);
      if (st.note) {
        lines.push(`- **Summary:** ${st.note}`);
      }
      if (st.goal) {
        lines.push("", "### What were you trying to accomplish?", st.goal);
      }
      if (st.friction) {
        lines.push("", "### Where did you hesitate, retry, or expect something different?", st.friction);
      }
      if (st.ctx) {
        lines.push("", "### Context Snapshot", "```text", st.ctx, "```");
      }
      return lines.join("\n");
    };

    const buildYakformsUrl = (st) => {
      if (!baseFormUrl) return "";
      try {
        const url = new URL(baseFormUrl, window.location.origin);
        if (st.moodSlug) url.searchParams.set("mood", st.moodSlug);
        if (st.areaSlugs.length > 0) url.searchParams.set("area", st.areaSlugs.join(","));
        if (st.note) url.searchParams.set("notes", st.note);
        if (st.goal) url.searchParams.set("goal", st.goal);
        if (st.friction) url.searchParams.set("friction", st.friction);
        if (st.ctx) url.searchParams.set("context", st.ctx);
        return url.toString();
      } catch (_) {
        const params = new URLSearchParams();
        if (st.moodSlug) params.set("mood", st.moodSlug);
        if (st.areaSlugs.length > 0) params.set("area", st.areaSlugs.join(","));
        const qs = params.toString();
        if (!qs) return baseFormUrl;
        return `${baseFormUrl}${baseFormUrl.includes("?") ? "&" : "?"}${qs}`;
      }
    };

    const buildGithubIssueUrl = (st) => {
      const params = new URLSearchParams();
      params.set("template", "feedback.yml");
      const titleSuffix = st.note || (st.mood ? `${st.mood}${st.areas.length ? ` (${st.areas.join(", ")})` : ""}` : "");
      if (titleSuffix) {
        params.set("title", `[feedback]: ${titleSuffix}`);
      }
      if (st.mood) {
        params.set("mood", st.mood);
      }
      const summaryParts = [];
      if (st.note) summaryParts.push(st.note);
      if (st.areas.length > 0) summaryParts.push(`Areas: ${st.areas.join(", ")}`);
      if (summaryParts.length > 0) {
        params.set("summary", summaryParts.join("\n"));
      }
      const frictionParts = [];
      if (st.goal) frictionParts.push(`Goal:\n${st.goal}`);
      if (st.friction) frictionParts.push(`Friction / expectations:\n${st.friction}`);
      if (frictionParts.length > 0) {
        params.set("friction", frictionParts.join("\n\n"));
      }
      if (st.ctx) {
        params.set("context", st.ctx);
      }
      return `${repoUrl}/issues/new?${params.toString()}`;
    };

    const syncUI = () => {
      const st = getState();
      const md = formatMarkdown(st);
      if (previewCode) {
        previewCode.textContent = md;
      }
      if (githubLink) {
        githubLink.setAttribute("href", buildGithubIssueUrl(st));
      }
      if (baseFormUrl) {
        const yUrl = buildYakformsUrl(st);
        yakformsLinks.forEach((a) => a.setAttribute("href", yUrl));
      }
      if (detailsEl && detailsBadge) {
        detailsBadge.textContent = detailsEl.open ? "Collapse ↑" : "Expand ↓";
      }
    };

    const hydrateFromHash = () => {
      const rawHash = window.location.hash ? window.location.hash.replace(/^#/, "") : "";
      if (!rawHash || !rawHash.includes("=")) return;

      const params = new URLSearchParams(rawHash);
      let hydratedAny = false;
      let hydratedTier2 = false;

      const moodParam = params.get("mood");
      if (moodParam) {
        const btn = matchMoodBtn(moodParam);
        if (btn) {
          moodBtns.forEach((b) => b.setAttribute("aria-pressed", String(b === btn)));
          hydratedAny = true;
        }
      }

      const rawAreas = params.getAll("area").concat(params.getAll("areas"));
      const areaTokens = rawAreas
        .flatMap((v) => String(v).split(/[,;|]+/))
        .map((s) => s.trim())
        .filter(Boolean);
      if (areaTokens.length > 0) {
        areaTokens.forEach((tok) => {
          const btn = matchAreaBtn(tok);
          if (btn) {
            btn.setAttribute("aria-pressed", "true");
            hydratedAny = true;
            hydratedTier2 = true;
          }
        });
      }

      const noteParam = params.get("note") || params.get("notes") || params.get("summary");
      if (noteParam && noteInput) {
        noteInput.value = noteParam;
        hydratedAny = true;
      }

      const goalParam = params.get("goal");
      if (goalParam && goalInput) {
        goalInput.value = goalParam;
        hydratedAny = true;
        hydratedTier2 = true;
      }

      const frictionParam = params.get("friction");
      if (frictionParam && frictionInput) {
        frictionInput.value = frictionParam;
        hydratedAny = true;
        hydratedTier2 = true;
      }

      const ctxParam = params.get("ctx") || params.get("context");
      if (ctxParam && ctxInput) {
        ctxInput.value = ctxParam;
        hydratedAny = true;
        hydratedTier2 = true;
      }

      if (hydratedTier2 && detailsEl) {
        detailsEl.open = true;
      }
      if (hydratedAny && hydratedBanner) {
        hydratedBanner.hidden = false;
      }
    };

    moodBtns.forEach((btn) => {
      btn.addEventListener("click", () => {
        const wasPressed = btn.getAttribute("aria-pressed") === "true";
        moodBtns.forEach((b) => b.setAttribute("aria-pressed", "false"));
        btn.setAttribute("aria-pressed", String(!wasPressed));
        syncUI();
      });
    });

    areaBtns.forEach((btn) => {
      btn.addEventListener("click", () => {
        const wasPressed = btn.getAttribute("aria-pressed") === "true";
        btn.setAttribute("aria-pressed", String(!wasPressed));
        syncUI();
      });
    });

    [noteInput, goalInput, frictionInput, ctxInput].forEach((inp) => {
      if (inp) {
        inp.addEventListener("input", syncUI);
      }
    });

    if (detailsEl) {
      detailsEl.addEventListener("toggle", syncUI);
    }

    const showStatus = (msg) => {
      if (!statusEl) return;
      statusEl.textContent = msg;
      window.clearTimeout(statusEl._timer);
      statusEl._timer = window.setTimeout(() => {
        statusEl.textContent = "";
      }, 4000);
    };

    copyBtns.forEach((btn) => {
      btn.addEventListener("click", async () => {
        const md = formatMarkdown(getState());
        try {
          await copyText(md);
          const orig = btn.getAttribute("data-orig-label") || btn.textContent;
          btn.setAttribute("data-orig-label", orig);
          btn.textContent = "Copied ✓";
          btn.classList.add("is-copied");
          showStatus("Copied formatted feedback Markdown to clipboard.");
          window.clearTimeout(btn._copyTimer);
          btn._copyTimer = window.setTimeout(() => {
            btn.textContent = orig;
            btn.classList.remove("is-copied");
          }, 1800);
        } catch (_) {
          showStatus("Could not access clipboard automatically — select the preview text above to copy.");
        }
      });
    });

    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        moodBtns.forEach((b) => b.setAttribute("aria-pressed", "false"));
        areaBtns.forEach((b) => b.setAttribute("aria-pressed", "false"));
        [noteInput, goalInput, frictionInput, ctxInput].forEach((inp) => {
          if (inp) inp.value = "";
        });
        if (hydratedBanner) hydratedBanner.hidden = true;
        syncUI();
        showStatus("Cleared feedback form fields.");
      });
    }

    if (yakformsBtn && baseFormUrl) {
      yakformsBtn.addEventListener("click", async () => {
        const st = getState();
        const md = formatMarkdown(st);
        const targetUrl = buildYakformsUrl(st);
        try {
          await copyText(md);
          showStatus("Copied feedback Markdown to clipboard — opening Yakforms…");
        } catch (_) {
          showStatus("Opening Yakforms…");
        }
        window.open(targetUrl, "_blank", "noopener");
      });
    }

    hydrateFromHash();
    syncUI();
    window.addEventListener("hashchange", () => {
      hydrateFromHash();
      syncUI();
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
    initFeedbackPage();
  });
  window.addEventListener("load", initScrollableRegions);
})();
