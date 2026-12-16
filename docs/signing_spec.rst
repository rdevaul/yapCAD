Package Signing Specification
=============================

**Version:** ``ycpkg-signing-v1.0``
**Status:** Implemented (Python API; no command-line tool yet)

1. Overview
-----------

This document specifies the package signing system for yapCAD
packages (``.ycpkg``), implemented in ``yapcad.package.signing``. The system
leverages existing PKI infrastructure (GPG or SSH keys) to allow individual
contributors to sign packages without requiring a centralized authority.

**Goals:**

- Enable cryptographic verification of package integrity and authorship
- Work with existing developer tooling (GPG, SSH)
- Support offline verification (no network required)
- Provide clear trust semantics for automation pipelines

**Non-Goals (deferred to future releases):**

- Multi-signature approval workflows
- Delegation and authority chains
- Centralized key servers or PKI infrastructure
- Revocation lists

2. Signing Methods
------------------

Two signing methods are supported:

2.1 GPG Signatures
~~~~~~~~~~~~~~~~~~

Uses GnuPG for signing. Keys are identified by fingerprint or key ID.
This is the preferred method for organizations with existing GPG infrastructure.

**Requirements:**

- ``gpg`` command-line tool installed
- Signing key in user's GPG keyring
- Public key available for verification

**Signature format:** Detached ASCII-armored (``.asc``)

2.2 SSH Signatures
~~~~~~~~~~~~~~~~~~

Uses SSH keys for signing (OpenSSH 8.0+). More accessible for developers
who already have SSH keys for Git/GitHub.

**Requirements:**

- ``ssh-keygen`` command-line tool (OpenSSH 8.0+)
- SSH private key (ed25519, rsa, ecdsa)
- Public key available for verification

**Signature format:** SSH signature format (``ssh-keygen -Y sign``)

3. What Gets Signed
-------------------

The signature covers a **canonical manifest hash**, not individual files.
This provides:

- Single signature covers entire package
- Manifest already contains hashes of all files
- Efficient verification (hash manifest, verify signature)

Verifying a signature proves only that the manifest is unchanged.  To check
that the files still match the hashes the manifest records, also run
``validate_package`` (``tools/ycpkg_validate.py``); validation does not look
at signatures, and signature verification does not look at files.

Because everything outside ``signatures`` is signed, **any** manifest change
invalidates existing signatures — including recording analysis results with
``tools/ycpkg_analyze.py``, adding exports, or ``recompute_hashes()``.  Finish
modifying a package before signing it.

3.1 Canonical Manifest Format
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Before signing, the manifest is canonicalized:

1. Load ``manifest.yaml`` as YAML
2. Remove the ``signatures`` section (if present)
3. Sort all keys alphabetically (recursive)
4. Serialize to JSON with sorted keys, no extra whitespace
5. Compute SHA-256 hash of UTF-8 encoded JSON bytes

This produces a deterministic hash regardless of YAML formatting.

3.2 Signed Content
~~~~~~~~~~~~~~~~~~

The signature is computed over:

.. code-block:: text

   ycpkg-manifest-v1\n
   <sha256_hex_lowercase>\n

The prefix ensures signatures can't be repurposed from other contexts.

4. Manifest Schema
------------------

Signatures are stored in the manifest:

.. code-block:: yaml

   # In manifest.yaml
   signatures:
     - signer: "Alice Developer <alice@example.com>"
       method: gpg
       key_id: "ABCD1234EFGH5678"
       timestamp: "2025-12-30T15:30:00Z"
       signature_file: "signatures/manifest.sig.asc"
       
     - signer: "bob@example.com"
       method: ssh
       key_id: "SHA256:abcd1234..."
       timestamp: "2025-12-30T16:00:00Z"
       signature_file: "signatures/manifest.sig.bob_example.com"

4.1 Signature Entry Fields
~~~~~~~~~~~~~~~~~~~~~~~~~~

Every entry has the same five fields:

- ``signer``: for GPG, the first user ID of the signing key; for SSH, the
  key's comment (from ``ssh-keygen -lf``).  ``sign_package(signer_name=...)``
  overrides it.  This is the signer's *claim*; trust decisions use the
  verified key, not this field.
- ``method``: ``gpg`` or ``ssh``
- ``key_id``: for GPG, the key ID; for SSH, the key's ``SHA256:`` fingerprint
- ``timestamp``: ISO 8601 timestamp of signing (self-reported)
- ``signature_file``: path to the signature file, relative to the package root

Public keys are not stored in the package; verifiers supply them through
their GPG keyring or an SSH ``allowed_signers`` file.

5. Package Layout
-----------------

.. code-block:: text

   my_design.ycpkg/
   ├── manifest.yaml
   ├── geometry/
   │   └── primary.json
   ├── signatures/                          # Signature files
   │   ├── manifest.sig.asc                 # GPG signature
   │   └── manifest.sig.bob_example.com     # SSH signature (from the key comment)
   └── ...

A GPG signature is always written to ``signatures/manifest.sig.asc``, so a
second GPG signature added with ``add=True`` overwrites the first one's file.
SSH signature files are named after the key comment (first 20 characters,
with ``@``, spaces and ``/`` replaced by ``_``).

6. Signing and Verifying (Python API)
-------------------------------------

There is no command-line tool for signing yet; use the API in
``yapcad.package`` (also importable from ``yapcad.package.signing``).

6.1 Signing a Package
~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   from yapcad.package import sign_package

   # GPG, default key (gpg --detach-sign)
   sign_package("my_design.ycpkg", method="gpg")

   # GPG, specific key
   sign_package("my_design.ycpkg", method="gpg", key_id="ABCD1234")

   # SSH (ssh-keygen -Y sign, namespace "ycpkg")
   sign_package("my_design.ycpkg", method="ssh", key_path="~/.ssh/id_ed25519")

   # Add a signature instead of replacing the existing list
   sign_package("my_design.ycpkg", method="ssh",
                key_path="~/.ssh/reviewer_key", add=True)

``sign_package`` returns a ``SignatureInfo`` and raises ``SigningError`` on
failure (missing manifest, missing key, tool not installed, signing failed).

6.2 Verifying Signatures
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   from yapcad.package import verify_package

   result = verify_package("my_design.ycpkg",
                           allowed_signers="trusted_signers")  # SSH trust
   result = verify_package("my_design.ycpkg", gpg_keyring="custom.gpg")  # GPG trust

   for sig in result.signatures:
       print(sig.signer, sig.method.value, sig.status.value, sig.error_message)

6.3 Listing Signatures
~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   from yapcad.package import list_signatures

   for sig in list_signatures("my_design.ycpkg"):
       print(sig.signer, sig.method.value, sig.key_id, sig.timestamp)

``list_signatures`` reads the manifest entries only; it verifies nothing.

7. Verification Semantics
-------------------------

7.1 Verification Levels
~~~~~~~~~~~~~~~~~~~~~~~

``VALID``
  Signature cryptographically valid AND signer key is trusted.
  
``VALID_UNTRUSTED``
  Signature cryptographically valid BUT signer key not trusted: not in the
  trust store, or (SSH) in ``allowed_signers`` without permission to sign
  ``ycpkg`` packages, or (GPG) expired. The manifest hasn't been changed
  since it was signed, but nothing vouches for who signed it.

``INVALID``
  Signature doesn't match manifest. Package may have been modified. A
  signature is always checked against the manifest, so a modified package
  is ``INVALID`` whether or not its signer is trusted.

``ERROR``
  Verification could not be done: the GPG public key is not in the keyring,
  the signature file is missing, or the tool is not installed. Nothing has
  been shown valid.

7.2 Trust Model
~~~~~~~~~~~~~~~

For GPG signatures:
  Key must be in GPG keyring with at least marginal trust.
  
For SSH signatures:
  Key must be in ``allowed_signers`` file (same format as git), under a
  principal allowed the ``ycpkg`` namespace. An entry restricted to
  ``namespaces="git"`` -- as git commit signing commonly sets up -- does not
  vouch for packages; use ``namespaces="git,ycpkg"``, or no restriction.
  The signer reported is the principal from that file, not the ``signer``
  the manifest names, which is outside what is signed.

7.3 Verification Output
~~~~~~~~~~~~~~~~~~~~~~~

``verify_package`` returns a ``VerificationResult``:

- ``package_path`` and ``manifest_hash`` (``sha256:<hex>`` of the canonical
  manifest);
- ``signatures``: one ``SignatureInfo`` per manifest entry, with ``signer``,
  ``method``, ``key_id``, ``timestamp``, ``signature_file``, ``status`` (a
  ``VerificationStatus``) and ``error_message``.  For a trusted signature,
  ``signer`` is the verified principal, not the name the manifest claims;
- ``errors`` and ``warnings`` (e.g. "Package has no signatures");
- properties ``is_valid`` (at least one ``VALID`` signature),
  ``trusted_signers``, ``untrusted_signers`` and ``overall_status``.

There is no JSON or exit-code form yet; a CI gate can test
``result.is_valid`` and exit accordingly.

8. API Surface
--------------

.. code-block:: python

   from yapcad.package.signing import (
       sign_package,
       verify_package,
       list_signatures,
       SignatureMethod,
       VerificationStatus,
       VerificationResult,
       SigningError,
   )
   
   # Sign a package
   sign_package(
       package_path="my_design.ycpkg",
       method=SignatureMethod.GPG,
       key_id="ABCD1234",
   )
   
   # Verify signatures
   result: VerificationResult = verify_package(
       package_path="my_design.ycpkg",
       allowed_signers="trusted_signers",
   )
   
   if result.is_valid:
       print(f"Package verified: {result.trusted_signers} trusted signatures")
   else:
       print(f"Verification failed: {result.errors}")

9. Security Considerations
--------------------------

9.1 What Signing Provides
~~~~~~~~~~~~~~~~~~~~~~~~~

- **Integrity:** Detect modifications to the manifest, and, together with
  ``validate_package`` (which checks every file against the manifest's
  hashes), to any file the manifest records
- **Attribution:** Identify who signed the package
- **Non-repudiation:** Signer cannot deny signing (if key is secured)

9.2 What Signing Does NOT Provide
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Authorization:** Signing doesn't grant permissions
- **Trust transitivity:** Signing by A doesn't imply trust in A's dependencies
- **Timestamp verification:** Timestamps are self-reported, not authenticated

9.3 Recommendations
~~~~~~~~~~~~~~~~~~~

1. Use hardware-backed keys (YubiKey, etc.) for high-value signatures
2. Verify signer identity out-of-band before trusting a key
3. Rotate signing keys periodically
4. Keep private keys secure (encrypted, limited access)

10. Interoperability
--------------------

10.1 Git Integration
~~~~~~~~~~~~~~~~~~~~

SSH signatures use the same format as Git commit signing:

.. code-block:: bash

   # Same allowed_signers file works for both, if its entries allow the
   # ycpkg namespace:
   #   you@example.com namespaces="git,ycpkg" ssh-ed25519 AAAA...
   git config --global gpg.ssh.allowedSignersFile ~/.ssh/allowed_signers

10.2 GitHub Verification
~~~~~~~~~~~~~~~~~~~~~~~~

Packages signed with SSH keys registered on GitHub can be verified using
GitHub's ``/users/{username}/keys`` API (future enhancement).

11. Future Extensions
---------------------

- **Multi-signature requirements:** Require N of M signatures for approval
- **Role-based signing:** Designer, reviewer, approver roles
- **Delegation:** Allow signing authority delegation
- **Revocation:** Handle compromised keys
- **Timestamping:** RFC 3161 trusted timestamps
- **Key discovery:** Automatic key retrieval from keyservers

12. Example Workflow
--------------------

.. code-block:: bash

   # Designer builds the package, runs analysis, then signs (signing last,
   # because recording results changes the manifest)
   python -m yapcad.dsl run design.dsl MAKE_PART --package part.ycpkg --name part --version 0.1.0
   python tools/ycpkg_analyze.py part.ycpkg --plan validation/plans/volume-check.yaml
   python -c "from yapcad.package import sign_package; sign_package('part.ycpkg', method='ssh', key_path='designer_key')"

   # Reviewer verifies, then adds a signature without modifying the package
   python -c "from yapcad.package import sign_package; sign_package('part.ycpkg', method='ssh', key_path='reviewer_key', add=True)"

   # CI checks files and signatures before deployment
   python tools/ycpkg_validate.py part.ycpkg
   python -c "import sys; from yapcad.package import verify_package; sys.exit(0 if verify_package('part.ycpkg', allowed_signers='trusted_signers').is_valid else 1)"

13. See Also
------------

- ``docs/ycpkg_spec.rst`` - Package specification
- ``docs/yapCADone.rst`` - yapCAD 1.0 roadmap
- OpenSSH ssh-keygen(1) - SSH signing documentation
- GnuPG gpg(1) - GPG signing documentation
