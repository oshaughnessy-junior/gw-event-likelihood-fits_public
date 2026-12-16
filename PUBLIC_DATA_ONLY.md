# Public input eligibility

This export contains 708 distinct certified fits in 77 collections.
See the [release inventory](README.md#collections) for the editions.

Only fits derived from verifiably public data may be distributed in this tree.
Recovery accuracy, collaborator authorization and a planned public release are
separate from public availability. Unverified inputs fail closed.

Each fit needs a certificate in `provenance/public_data_certificates.json`, bound
to its event and exact coefficient SHA256. The certificate names a hash-verified
`public-fit-source-proof-v1` JSON evidence file. The runtime validates its release
DOI/version, public file URL, released and observed file checksums, exact file and
reference hashes, posterior group and producer revision.

Supported evidence routes are an exact public-release file match, a versioned DCC archive-member witness, or a reproducible
public posterior-and-prior equivalence witness. A separate public reproduction
validator is not implemented; that route fails closed.
An equivalence witness must identify every used column and weight and bind equal
canonical hashes for the original/public samples and priors. Changes in file
packaging alone need not force a refit. Nonidentical inference inputs require a
new fit edition and independent scientific validation.

Direct-strain updates use `public_strain_and_pe_equivalence`. This route binds
the certified parent, every used posterior column, the adopted nuisance prior,
aligned strain samples and PSD values to public sources. The recorded source
cache, channels and PSD files must match those audited inputs. Normalization
must use the public evidence constants. The runtime checks cached witnesses and
hashes; it does not download strain or establish scientific acceptance.

The GW241011 bounded-tail edition is experimental and requires explicit scoped
access. Its population check covers the declared 4D approximation and event
domain. Original parent validation failures remain recorded. This edition does
not grant unrestricted population or pointwise-likelihood approval.

Provenance records may describe withdrawn products; they do not grant access to
missing coefficients. No opt-in candidate flag bypasses public eligibility.
Synthetic unit tests use explicitly fabricated fixtures, never observational
coefficients. New release paths and DOI labels must not be substituted for proof.

When official Zenodo metadata supplies no human version, the only supported
alternative is an exact `record:<record_id>` version with
`release_version_source=zenodo_record_id`, bound to the actual record ID, DOI and
file checksum. Inferred filename versions and `latest` aliases are rejected.


## GWTC-2 DCC archive members

The long-EM 4D edition supports the pinned public document `P2000223-v7`.
A saved public landing page must list the archive URL.
The builder downloads each archive through anonymous HTTPS and checks its SHA256.
It reads the named regular HDF5 member and compares its hash to the fit source.
The runtime binds the page, archive, member, posterior group, reference and model.
The witness labels its checksum authority as observed HTTPS retrieval.
It does not claim a publisher-issued checksum or invent a Zenodo record.
The archive and member names are the event identity, except for one pinned short name:
GW190412_053044 is `GW190412.tar`.
Other DCC documents and versions fail closed.

The current long-EM edition adds 203 candidates with native shape checks on three splits.
Broader-prior verdicts remain recorded and do not filter this edition.
The consumer selection names the current preferred public fits for each paper event.

## Versioned native files for GW170817 and GW190425

The native tidal collections use a pinned author Git object for GW170817 and
LIGO DCC document P2000026-v2 for GW190425. The retrieval witness records the
SHA256 observed over anonymous HTTPS, the exact file and posterior group, and
the hash of the official metadata snapshot. The GW170817 retrieval also checks
the Git blob against the pinned API object. The observed digest is a retrieval
measurement. Each fit certificate binds it to the exact coefficient and
original-group reference. The runtime accepts these two explicit release pins.
