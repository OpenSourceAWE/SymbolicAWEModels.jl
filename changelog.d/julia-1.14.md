### Added

- Julia 1.14 support: the compat entry allows it, `bin/install` installs it (`+1.14`, `--version 1.14` or its menu), `bin/update_default_manifests` updates its manifest, `Manifest-v1.14.toml.default` seeds it, and CI tests it on Ubuntu with its release candidate until 1.14.0 is out.
- `bin/install` takes a juliaup channel with a suffix, such as `+1.14+opt`: Julia runs from that channel, and the manifests and system image are those of its version, 1.14. Its menu offers 1.13, 1.14 and 1.14+opt, no longer 1.12 (which `+1.12` still installs), and takes the current juliaup channel as the default, or the plain channel of its version, or 1.13; it labels the default "current" only when it is the current channel.
- `bin/install` asked for a plain version such as 1.14 that juliaup has not installed runs from its `+opt` channel, `1.14+opt`, if that one is installed, instead of installing a second build of the same version. This also holds for `bin/update_default_manifests`.

### Changed

- `bin/install` checks the Julia version before `juliaup add`, so an unsupported channel is no longer installed before the error.
- CI no longer tests Julia 1.12; its coverage jobs run on 1.13.
