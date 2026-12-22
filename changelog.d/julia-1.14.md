### Added

- Julia 1.14 support: the compat entry allows it, `bin/install` installs it (`+1.14`, `--version 1.14` or its menu), `bin/update_default_manifests` updates its manifest, `Manifest-v1.14.toml.default` seeds it, and CI tests it on Ubuntu with its release candidate until 1.14.0 is out.
- `bin/install` takes a juliaup channel with a suffix, such as `+1.14+opt`: Julia runs from that channel, and the manifests and system image are those of its version, 1.14. Its menu offers 1.13, 1.14 and 1.14+opt, and takes the current juliaup channel as the default, or the plain channel of its version, or 1.13; it labels the default "current" only when it is the current channel.
- `bin/install` asked for a plain version such as 1.14 that juliaup has not installed runs from its `+opt` channel, `1.14+opt`, if that one is installed, instead of installing a second build of the same version. This also holds for `bin/update_default_manifests`.

### Changed

- `bin/install` checks the Julia version before `juliaup add`, so an unsupported channel is no longer installed before the error.
- CI runs its coverage jobs on Julia 1.13.

### Removed

- Julia 1.12 is no longer supported: the compat entry is `julia = "1.13, 1.14"`, `bin/install` refuses 1.12, `bin/update_default_manifests` no longer updates it, `Manifest-v1.12.toml.default` is removed, and CI no longer tests it.
