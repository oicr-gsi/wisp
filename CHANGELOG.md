# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2025-11-30
### Added
- Add the first workable version.

## [1.0.3] - 2026-01-31
### Added
- Added annotate sage vcf with purple

## [1.0.4] - 2026-02-10
- update sage version to 4.2, wisp version to 1.2, so sage vcf will
includes AED will field which will be a filter in wisp
- sage_append use purple vcf as input instead of sage_primary
- removed annotate plasma with purple task
- removed merge bqr task
- wisp use skip_bqr option, and will provision out somatic_variant_tsv
separately

## [1.0.5] - 2026-02-12
### Added
- Added PAVE task

### Changed
- SAGE append not run in parallel
- WISP uses bqr_dor from sage_append

## [3.0.0] - 2026-09-16
### Added
- A brand new version based on oncoanalyser/3.0.0

## [3.1.0] - 2026-09-24
### Added
- Label each row of the summary with the sample it came from.

### Fixed
- Pass the sequencing platform to WISP, which otherwise applies its Illumina
error model to every sample whatever the run.

## [3.2.0] - 2026-09-25
### Changed
- Measure every sample in one SAGE append and one WISP call rather than a pair per
sample, which the tool supports once the sample list is separated by semicolons.
- Refuse a run that asks for copy-number evidence alongside further samples.
- Give SAGE somatic a smaller share of its memory as heap, leaving room for the
mappings and page cache it needs alongside.
- Ask for copy-number evidence only when requested, rather than by default.

## [3.3.0] - 2026-09-29
### Added
- A reduced summary, `{prefix}.wisp_SNV_summary.tsv`, carrying only the fields an
SNV-MRD assessment reads. The dual-strand fields, which report a separate assessment
made over duplex fragments, and the copy-number fields are left out; the full summary
still carries them.

### Fixed
- Give SAGE somatic enough memory for the tumour-in-normal analysis it runs after
calling, which was exhausting the heap on larger primaries.
- Append each sample separately again. One call for all of them opens an alignment
reader per sample for every region it works on, which exhausts its heap on a pool and
loses every sample when it fails. WISP still runs once over the resulting VCFs.

## [3.3.1] - 2026-10-15
### Fixed
- Append and estimate each sample separately again, as before 3.2.0. The estimator reads
a single somatic VCF, so the only way to measure several samples in one call is to append
them in one call, and that holds an alignment reader per sample for every region it works
on -- which exhausts its heap on a control pool and loses every sample when it fails.

## [3.3.2] - 2026-10-16
### Fixed
- Unpack container images somewhere that allows execution. The runtime's own default
reaches a directory mounted noexec on some clusters, where unpacking succeeds and the
first command inside the container fails. Each candidate is now tested by running
something from it, bare `/tmp` is refused, and a run where none is usable stops with
that reason rather than part way into a container.
- Bind the scheduler's temporary directory into the containers. It is not always on the
same filesystem as the task directory, and the engine points each tool's own temporary
files at it, so a tool that writes one failed on a path it could not see.

## [3.4.0] - 2026-10-23
### Added
- Filter the primary's somatic call set and write the result beside it in the primary
archive, with a report of what each condition costs and how many sites remain usable.
- `use_primary_filters`, choosing whether the longitudinal stage force-calls that filtered
site list or the full call set.

## [3.4.1] - 2026-11-10
### Fixed
- Only plain files are declared as the AMBER, COBALT and PURPLE output. A plot directory
left among them fails the task that reads those outputs, because the engine delivers files
rather than directories. Anything that is not a file is now archived where it sits and then
removed, rather than moved aside: a move is a recursive copy on a mounted object store and
runs out of file descriptors, and the failure went unnoticed because a command that fails
inside `find -exec` does not set find's exit status. A directory left behind now stops the
task instead.

### Added
- `outputDirectory`, copying the workflow outputs there and writing a manifest of where
each one landed. Unset, nothing is copied. It exists for a site where the engine's own
final-outputs setting is unavailable, or where that setting would read and rewrite every
byte through the running node instead of copying within one store.

### Fixed
- Unpacking an archive no longer restores ownership, permissions or timestamps. A mounted
object store does not carry them and refuses to set them, which failed the extraction;
nothing downstream reads any of the three.
- The regression summary records the reference by name rather than by install path. The
path differs between sites and between builds of the same module, so a baseline taken on
one cluster could not match a run on another although nothing about the result differed.

## [3.4.3] - 2026-11-27
### Fixed
- Only plain files are declared as the output of the task that unpacks a primary archive.
The archive carries the plot directories the primary stage wrote, and the engine delivers
files rather than directories, so the task that read those outputs failed to localize
them. They are removed before the outputs are globbed; the archive still carries them and
nothing downstream reads them.

## [3.5.0] - 2026-12-02
### Added
- The primary archive carries the COBALT and SAGE output alongside PURPLE and AMBER. A
PE run still reads only PURPLE; the rest is kept because none of it can be recomputed once
the alignments it came from are deleted. Archives made before this are unaffected.
