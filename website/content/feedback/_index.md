+++
title = "Product Feedback"
description = "Share a 15-second workflow pulse or structured multiphysics workbench feedback — with zero background telemetry and client-side URL fragment pre-filling from the desktop app."
template = "feedback.html"

[extra]
kicker = "WORKFLOW PULSE · GUIDED FEEDBACK · ZERO TELEMETRY"
+++

## Privacy & How Desktop Handoff Works

`nyx` collects **zero background telemetry**, analytics, or crash pings. When you invoke **Help → Send Feedback…** inside the desktop workbench (or follow a feedback link after running a simulation), the app opens this page with a URL fragment (`#mood=...&area=...&note=...&ctx=...`).

- **Client-side only (`window.location.hash`):** RFC 3986 URL fragments are never transmitted in HTTP requests and never appear in web server logs.
- **Inspectable before sending:** Your browser reads the `#` fragment locally to pre-select mood and workflow area chips and populate the **Context Snapshot** box, so you can review, edit, or delete every character before copying or submitting via Yakforms or GitHub Issues.
