### Changed

- BREAKING: a system built in Julia names no materials unless it has its own. A segment from KiteGeometry's `line_segment` or `expand_tether!` carries its own material, and `system_definition` lists each distinct one in the definition's `materials`, so `KiteGeometry.MaterialTable` is gone and neither function takes one: write `line_segment(name, points, set; ...)`. A tube or segment may also be given its `Material` itself, and `materials=` holds only rows a system names by name.
