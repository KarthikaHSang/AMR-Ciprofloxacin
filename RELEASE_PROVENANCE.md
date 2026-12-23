# Release provenance and redaction record

## Manifest author-field redactions

For this public release, the `authors` field in the following copied
Pixi manifests contains the author's full name without the email address:

- `mlst_environment/pixi.toml`
- `investigations/phase2_discordant/amrfinder_st73/pixi.toml`

These are intentional privacy redactions made only in the release workspace.
The original project manifests were retained unchanged.

The corresponding lockfiles were copied without modification. The original
Phase 2 checksum manifests were not copied as verification manifests for
the redacted release files.

The release-specific SHA-256 manifest (`SHA256SUMS.txt`) was generated
after the release contents were finalised. It records checksums for the
65 release payload files and excludes the checksum manifest itself.

## Evidence preservation

The Phase 2 evidence files were copied from the original project and
verified against their source files using SHA-256. The copied evidence
matched byte-for-byte, except for the explicitly documented AMRFinderPlus
Pixi manifest author-field redaction.

The original project and its frozen Phase 2 evidence package were not
modified during release preparation.
