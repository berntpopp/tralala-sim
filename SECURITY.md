# Security Policy

Thank you for helping us keep this project secure.

## Reporting Security Issues

Please report security vulnerabilities through GitHub's private vulnerability
reporting: open a report at
https://github.com/berntpopp/tralala-sim/security/advisories/new. Only the
maintainers can read it. Please do **not** report vulnerabilities by filing a
public issue.

A useful report names the tralala-sim version (`tralala-sim --version` or the
commit), the command, and a minimal synthetic input that triggers the problem.
Use synthetic or public data only. Never attach patient data or other
identifiable sequencing data.

We will acknowledge your report, investigate, and keep you informed of the
resolution. Please give us a reasonable opportunity to address the issue before
any public disclosure.

## Sending a Fix

If you have a patch for a security vulnerability, submit it through the private
temporary fork in the GitHub security advisory. Never open a public pull request
or push a public branch before the advisory is published.

## Supported Versions

Security fixes go into the latest minor release. Older releases are not
patched; upgrade to the latest release.

| Version | Supported |
|---------|-----------|
| Latest minor release | yes |
| Older releases | no |

## Scope

tralala-sim reads locus packs, run configs, adapter and aligner templates,
FASTA, BED, and TSV files that may come from untrusted sources. It also runs
configured external tools. A crash, hang, unbounded memory use, command
injection, or wrong truth output on a crafted input is in scope.

## Intended Use

tralala-sim is research software that generates synthetic sequencing data for
method development and benchmarking. It is not a medical device and is not
certified for clinical diagnostic use. Its outputs must not be used for patient
care without independent validation in an accredited setting.
