### Added

- Julia 1.14 support: the compat entry allows it, `bin/install` installs it (`+1.14`, `--version 1.14` or option 3 of its menu, which also takes a channel such as `1.14+opt` as the current version), `bin/update_default_manifests` updates its manifest, `Manifest-v1.14.toml.default` seeds it, and CI tests it on Ubuntu with its release candidate until 1.14.0 is out.
