+++
title = "Engineering Notes"
description = "Clear, in-depth technical notes on nyx solver mathematics, finite-element design choices, retained legacy routines, and honest engineering limits."
template = "notes/list.html"
page_template = "notes/page.html"
sort_by = "date"
+++

These notes explain how `nyx` works under the hood across `geom`, `femcore`, `nyx-dfs`, `nyx-sms`, `nyx-ems`, `nyx-analysis`, `nyx-storage`, and `nyx-engine`. Each note opens with the practical problem being solved before walking through exact equations, benchmark numbers, source files, and known limits—including ideas that lost in benchmarks and stayed on the shelf.

*Interactive architecture diagrams in Notes 06–09 use [Colorfigures](https://april-zhu.com/colorfigures) by April Zhu (MIT Licence), adapted to match the `nyx` palette — click **Open full view ↗** on any diagram for full view and April Zhu's skill link.*
