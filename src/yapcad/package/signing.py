"""Package signing and verification for yapCAD packages.

This module provides cryptographic signing and verification of .ycpkg packages
using GPG or SSH keys. It enables individual contributors to sign packages
without requiring a centralized authority.

Usage:
    from yapcad.package.signing import sign_package, verify_package
    
    # Sign with GPG
    sign_package("my_design.ycpkg", method="gpg", key_id="ABCD1234")
    
    # Sign with SSH
    sign_package("my_design.ycpkg", method="ssh", key_path="~/.ssh/id_ed25519")
    
    # Verify
    result = verify_package("my_design.ycpkg")
    if result.is_valid:
        print(f"Verified: {result.trusted_signers} trusted signatures")
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any, Dict, List, Optional

import yaml


class SignatureMethod(Enum):
    """Supported signature methods."""
    GPG = "gpg"
    SSH = "ssh"


class VerificationStatus(Enum):
    """Verification result status."""
    VALID = "VALID"              # Signature valid and signer trusted
    VALID_UNTRUSTED = "VALID_UNTRUSTED"  # Signature valid but signer not trusted
    INVALID = "INVALID"          # Signature doesn't match
    ERROR = "ERROR"              # Verification failed (missing key, etc.)


@dataclass
class SignatureInfo:
    """Information about a single signature."""
    signer: str
    method: SignatureMethod
    key_id: str
    timestamp: str
    signature_file: str
    status: Optional[VerificationStatus] = None
    error_message: Optional[str] = None


@dataclass
class VerificationResult:
    """Result of package verification."""
    package_path: str
    manifest_hash: str
    signatures: List[SignatureInfo] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    
    @property
    def is_valid(self) -> bool:
        """True if at least one trusted signature is valid."""
        return any(s.status == VerificationStatus.VALID for s in self.signatures)
    
    @property
    def trusted_signers(self) -> int:
        """Number of valid, trusted signatures."""
        return sum(1 for s in self.signatures if s.status == VerificationStatus.VALID)
    
    @property
    def untrusted_signers(self) -> int:
        """Number of valid but untrusted signatures."""
        return sum(1 for s in self.signatures if s.status == VerificationStatus.VALID_UNTRUSTED)
    
    @property
    def overall_status(self) -> VerificationStatus:
        """Overall verification status."""
        if self.errors:
            return VerificationStatus.ERROR
        if self.trusted_signers > 0:
            return VerificationStatus.VALID
        if self.untrusted_signers > 0:
            return VerificationStatus.VALID_UNTRUSTED
        if any(s.status == VerificationStatus.INVALID for s in self.signatures):
            return VerificationStatus.INVALID
        return VerificationStatus.ERROR


class SigningError(Exception):
    """Error during signing operation."""
    pass


class VerificationError(Exception):
    """Error during verification operation."""
    pass


def _compute_canonical_manifest_hash(manifest_path: Path) -> str:
    """Compute canonical hash of manifest for signing.
    
    The manifest is canonicalized by:
    1. Loading as YAML
    2. Removing the 'signatures' section
    3. Sorting all keys recursively
    4. Serializing to JSON
    5. Computing SHA-256
    """
    with open(manifest_path, 'r', encoding='utf-8') as f:
        data = yaml.safe_load(f)
    
    # Remove signatures section (we're signing the content, not the signatures)
    if 'signatures' in data:
        data = {k: v for k, v in data.items() if k != 'signatures'}
    
    # Canonicalize: sort keys, compact JSON
    canonical = json.dumps(data, sort_keys=True, separators=(',', ':'))
    
    # Compute hash
    hash_bytes = hashlib.sha256(canonical.encode('utf-8')).digest()
    return hash_bytes.hex()


def _create_signable_content(manifest_hash: str) -> bytes:
    """Create the content to be signed.
    
    Format:
        ycpkg-manifest-v1\n
        <sha256_hex>\n
    """
    content = f"ycpkg-manifest-v1\n{manifest_hash}\n"
    return content.encode('utf-8')


def _sign_with_gpg(content: bytes, key_id: Optional[str] = None) -> tuple[str, str, str]:
    """Sign content with GPG.
    
    Returns: (signature_armored, signer_id, key_id)
    """
    cmd = ["gpg", "--armor", "--detach-sign"]
    if key_id:
        cmd.extend(["--local-user", key_id])
    
    try:
        result = subprocess.run(
            cmd,
            input=content,
            capture_output=True,
            check=True
        )
        signature = result.stdout.decode('utf-8')
    except subprocess.CalledProcessError as e:
        raise SigningError(f"GPG signing failed: {e.stderr.decode('utf-8')}")
    except FileNotFoundError:
        raise SigningError("GPG not found. Install GnuPG to use GPG signing.")
    
    # Get signer info
    try:
        list_result = subprocess.run(
            ["gpg", "--list-keys", "--with-colons", key_id or ""],
            capture_output=True,
            check=True
        )
        lines = list_result.stdout.decode('utf-8').split('\n')
        signer_id = ""
        actual_key_id = key_id or ""
        for line in lines:
            parts = line.split(':')
            if parts[0] == 'uid' and not signer_id:
                signer_id = parts[9]
            elif parts[0] == 'pub':
                actual_key_id = parts[4]
    except Exception:
        signer_id = key_id or "unknown"
        actual_key_id = key_id or "unknown"
    
    return signature, signer_id, actual_key_id


def _sign_with_ssh(content: bytes, key_path: Path, namespace: str = "ycpkg") -> tuple[str, str, str]:
    """Sign content with SSH key.
    
    Returns: (signature, signer_id, key_fingerprint)
    """
    key_path = Path(key_path).expanduser()
    if not key_path.exists():
        raise SigningError(f"SSH key not found: {key_path}")
    
    # Write content to temp file (ssh-keygen needs file input)
    with tempfile.NamedTemporaryFile(mode='wb', delete=False) as f:
        f.write(content)
        content_file = f.name
    
    try:
        # Sign
        sig_file = content_file + ".sig"
        result = subprocess.run(
            ["ssh-keygen", "-Y", "sign", "-f", str(key_path), "-n", namespace, content_file],
            capture_output=True,
            check=True
        )
        
        # Read signature
        with open(sig_file, 'r') as f:
            signature = f.read()
        
        # Get key fingerprint
        fp_result = subprocess.run(
            ["ssh-keygen", "-lf", str(key_path)],
            capture_output=True,
            check=True
        )
        fp_line = fp_result.stdout.decode('utf-8').strip()
        # Format: "256 SHA256:xxxx comment (type)"
        parts = fp_line.split()
        fingerprint = parts[1] if len(parts) > 1 else "unknown"
        signer_id = parts[2] if len(parts) > 2 else str(key_path.name)
        
    except subprocess.CalledProcessError as e:
        raise SigningError(f"SSH signing failed: {e.stderr.decode('utf-8')}")
    except FileNotFoundError:
        raise SigningError("ssh-keygen not found. OpenSSH 8.0+ required for SSH signing.")
    finally:
        # Cleanup
        Path(content_file).unlink(missing_ok=True)
        Path(content_file + ".sig").unlink(missing_ok=True)
    
    return signature, signer_id, fingerprint


#: gpg status keywords (``--status-fd``) for the trust it places in a key.
#: The spec (signing_spec.rst, 7.2) counts marginal trust or better.
_GPG_TRUSTED = ("TRUST_MARGINAL", "TRUST_FULLY", "TRUST_ULTIMATE")


def _verify_gpg_signature(content: bytes, signature: str, keyring: Optional[Path] = None) -> tuple[VerificationStatus, str, Optional[str]]:
    """Verify GPG signature.

    gpg's machine-readable status lines (``--status-fd``) decide the result,
    not its human-readable messages, which change between versions and
    locales.  A signature gpg cannot check -- its key is not in the keyring
    -- is an ``ERROR``, not ``VALID_UNTRUSTED``: nothing about it has been
    shown to be valid.

    Returns: (status, signer_id, error_message)
    """
    with tempfile.NamedTemporaryFile(mode='wb', delete=False, suffix='.content') as f:
        f.write(content)
        content_file = f.name

    with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.sig') as f:
        f.write(signature)
        sig_file = f.name

    try:
        # Options must come before --verify, or gpg reads them as files.
        cmd = ["gpg", "--batch", "--status-fd", "1"]
        if keyring:
            cmd.extend(["--keyring", str(keyring)])
        cmd.extend(["--verify", sig_file, content_file])

        result = subprocess.run(cmd, capture_output=True)
        stderr = result.stderr.decode('utf-8', errors='replace')
        status = {}
        for line in result.stdout.decode('utf-8', errors='replace').splitlines():
            if line.startswith("[GNUPG:] "):
                keyword, _, rest = line[len("[GNUPG:] "):].partition(" ")
                status[keyword] = rest

        def uid(keyword):
            # "<long key id> <user id>"
            return status[keyword].partition(" ")[2] or "unknown"

        if "BADSIG" in status:
            return VerificationStatus.INVALID, uid("BADSIG"), "Signature does not match the manifest"
        if "REVKEYSIG" in status:
            return VerificationStatus.INVALID, uid("REVKEYSIG"), "Signed with a revoked key"
        if "NO_PUBKEY" in status or "ERRSIG" in status:
            return VerificationStatus.ERROR, "unknown", "Public key not found; the signature could not be checked"
        if "EXPKEYSIG" in status:
            return VerificationStatus.VALID_UNTRUSTED, uid("EXPKEYSIG"), "Signed with an expired key"
        if "GOODSIG" in status and "VALIDSIG" in status and result.returncode == 0:
            signer = uid("GOODSIG")
            if any(t in status for t in _GPG_TRUSTED):
                return VerificationStatus.VALID, signer, None
            return VerificationStatus.VALID_UNTRUSTED, signer, "Signer's key is not trusted"
        return VerificationStatus.ERROR, "unknown", stderr.strip() or "gpg could not verify the signature"

    except FileNotFoundError:
        return VerificationStatus.ERROR, "unknown", "GPG not found"
    finally:
        Path(content_file).unlink(missing_ok=True)
        Path(sig_file).unlink(missing_ok=True)


def _ssh_keygen(args: List[str], content: Optional[bytes] = None) -> subprocess.CompletedProcess:
    return subprocess.run(["ssh-keygen", "-Y", *args], input=content or b"",
                          capture_output=True)


def _verify_ssh_signature(
    content: bytes,
    signature: str,
    allowed_signers: Optional[Path] = None,
    namespace: str = "ycpkg"
) -> tuple[VerificationStatus, str, Optional[str]]:
    """Verify SSH signature.

    The signature is always checked against ``content`` first, with the
    public key it carries (``ssh-keygen -Y check-novalidate``).  One that
    does not match is ``INVALID``, whether or not anyone is trusted: a
    package changed after signing must never pass as merely untrusted.

    Trust is then a question of whose key it is.  ``find-principals`` looks
    the key up in ``allowed_signers``, and ``verify`` checks the signature
    as that principal, which also applies the file's restrictions -- an
    entry limited to ``namespaces="git"`` does not vouch for packages, which
    are signed in the ``ycpkg`` namespace.

    Returns: (status, signer_id, error_message)
    """
    with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.sig') as f:
        f.write(signature)
        sig_file = f.name

    try:
        check = _ssh_keygen(["check-novalidate", "-n", namespace, "-s", sig_file],
                            content)
        if check.returncode != 0:
            return (VerificationStatus.INVALID, "unknown",
                    check.stderr.decode('utf-8', errors='replace').strip()
                    or "Signature does not match the manifest")
        if not allowed_signers:
            return (VerificationStatus.VALID_UNTRUSTED, "unknown",
                    "Signature matches, but no allowed_signers file was given "
                    "to say who may sign")
        if not allowed_signers.exists():
            return (VerificationStatus.VALID_UNTRUSTED, "unknown",
                    f"Signature matches, but allowed_signers file not found: "
                    f"{allowed_signers}")

        found = _ssh_keygen(["find-principals", "-f", str(allowed_signers),
                             "-s", sig_file])
        principals = [p for p in found.stdout.decode('utf-8').split()
                      if p] if found.returncode == 0 else []
        if not principals:
            return (VerificationStatus.VALID_UNTRUSTED, "unknown",
                    "Signer's key is not in allowed_signers")
        refused = ""
        for principal in principals:
            verified = _ssh_keygen(["verify", "-f", str(allowed_signers),
                                    "-I", principal, "-n", namespace,
                                    "-s", sig_file], content)
            if verified.returncode == 0:
                return VerificationStatus.VALID, principal, None
            refused = verified.stderr.decode('utf-8', errors='replace').strip()
        return (VerificationStatus.VALID_UNTRUSTED, principals[0],
                f"Signer is in allowed_signers but not allowed to sign "
                f"'{namespace}' packages ({refused})")

    except FileNotFoundError:
        return VerificationStatus.ERROR, "unknown", "ssh-keygen not found"
    finally:
        Path(sig_file).unlink(missing_ok=True)


def sign_package(
    package_path: str | Path,
    method: str | SignatureMethod = SignatureMethod.GPG,
    key_id: Optional[str] = None,
    key_path: Optional[str | Path] = None,
    add: bool = False,
    signer_name: Optional[str] = None,
) -> SignatureInfo:
    """Sign a yapCAD package.
    
    Args:
        package_path: Path to .ycpkg package directory
        method: "gpg" or "ssh"
        key_id: GPG key ID (for GPG signing)
        key_path: Path to SSH private key (for SSH signing)
        add: If True, add signature without removing existing ones
        signer_name: Override signer name in signature entry
        
    Returns:
        SignatureInfo for the new signature
    """
    pkg_path = Path(package_path)
    manifest_path = pkg_path / "manifest.yaml"
    
    if not manifest_path.exists():
        raise SigningError(f"Package manifest not found: {manifest_path}")
    
    # Convert method to enum
    if isinstance(method, str):
        method = SignatureMethod(method.lower())
    
    # Compute manifest hash
    manifest_hash = _compute_canonical_manifest_hash(manifest_path)
    content = _create_signable_content(manifest_hash)
    
    # Create signatures directory
    sig_dir = pkg_path / "signatures"
    sig_dir.mkdir(exist_ok=True)
    
    # Sign based on method
    timestamp = datetime.now(timezone.utc).isoformat()
    
    if method == SignatureMethod.GPG:
        signature, signer_id, actual_key_id = _sign_with_gpg(content, key_id)
        sig_file = sig_dir / "manifest.sig.asc"
        sig_file.write_text(signature)
        
        sig_info = SignatureInfo(
            signer=signer_name or signer_id,
            method=method,
            key_id=actual_key_id,
            timestamp=timestamp,
            signature_file=f"signatures/{sig_file.name}",
        )
    else:
        if not key_path:
            raise SigningError("SSH signing requires key_path")
        signature, signer_id, fingerprint = _sign_with_ssh(content, Path(key_path))
        
        # Generate unique filename for SSH signatures
        safe_name = signer_id.replace('@', '_').replace(' ', '_').replace('/', '_')[:20]
        sig_file = sig_dir / f"manifest.sig.{safe_name}"
        sig_file.write_text(signature)
        
        sig_info = SignatureInfo(
            signer=signer_name or signer_id,
            method=method,
            key_id=fingerprint,
            timestamp=timestamp,
            signature_file=f"signatures/{sig_file.name}",
        )
    
    # Update manifest
    with open(manifest_path, 'r', encoding='utf-8') as f:
        manifest = yaml.safe_load(f)
    
    sig_entry = {
        "signer": sig_info.signer,
        "method": sig_info.method.value,
        "key_id": sig_info.key_id,
        "timestamp": sig_info.timestamp,
        "signature_file": sig_info.signature_file,
    }
    
    if add and "signatures" in manifest:
        manifest["signatures"].append(sig_entry)
    else:
        manifest["signatures"] = [sig_entry]
    
    with open(manifest_path, 'w', encoding='utf-8') as f:
        yaml.safe_dump(manifest, f, default_flow_style=False, sort_keys=False)
    
    return sig_info


def verify_package(
    package_path: str | Path,
    allowed_signers: Optional[str | Path] = None,
    gpg_keyring: Optional[str | Path] = None,
) -> VerificationResult:
    """Verify signatures on a yapCAD package.
    
    Args:
        package_path: Path to .ycpkg package directory
        allowed_signers: Path to SSH allowed_signers file
        gpg_keyring: Path to custom GPG keyring
        
    Returns:
        VerificationResult with status of all signatures
    """
    pkg_path = Path(package_path)
    manifest_path = pkg_path / "manifest.yaml"
    
    if not manifest_path.exists():
        return VerificationResult(
            package_path=str(pkg_path),
            manifest_hash="",
            errors=["Package manifest not found"]
        )
    
    # Compute expected manifest hash
    manifest_hash = _compute_canonical_manifest_hash(manifest_path)
    content = _create_signable_content(manifest_hash)
    
    # Load manifest
    with open(manifest_path, 'r', encoding='utf-8') as f:
        manifest = yaml.safe_load(f)
    
    result = VerificationResult(
        package_path=str(pkg_path),
        manifest_hash=f"sha256:{manifest_hash}",
    )
    
    signatures = manifest.get("signatures", [])
    if not signatures:
        result.warnings.append("Package has no signatures")
        return result
    
    # Verify each signature
    for sig_entry in signatures:
        method_str = sig_entry.get("method", "gpg")
        try:
            method = SignatureMethod(method_str)
        except ValueError:
            result.errors.append(f"Unknown signature method: {method_str}")
            continue
        
        sig_file_path = pkg_path / sig_entry.get("signature_file", "")
        if not sig_file_path.exists():
            sig_info = SignatureInfo(
                signer=sig_entry.get("signer", "unknown"),
                method=method,
                key_id=sig_entry.get("key_id", "unknown"),
                timestamp=sig_entry.get("timestamp", ""),
                signature_file=sig_entry.get("signature_file", ""),
                status=VerificationStatus.ERROR,
                error_message="Signature file not found"
            )
            result.signatures.append(sig_info)
            continue
        
        signature = sig_file_path.read_text()
        
        if method == SignatureMethod.GPG:
            status, signer, error = _verify_gpg_signature(
                content, signature, 
                keyring=Path(gpg_keyring).expanduser() if gpg_keyring else None
            )
        else:
            status, signer, error = _verify_ssh_signature(
                content, signature,
                allowed_signers=(Path(allowed_signers).expanduser()
                                 if allowed_signers else None)
            )
        
        # The manifest's signer field is the signer's own claim; a trusted
        # verification names who actually holds the key.
        claimed = sig_entry.get("signer", signer)
        sig_info = SignatureInfo(
            signer=(signer if status == VerificationStatus.VALID
                    and not any(c in signer for c in "*?") else claimed),
            method=method,
            key_id=sig_entry.get("key_id", "unknown"),
            timestamp=sig_entry.get("timestamp", ""),
            signature_file=sig_entry.get("signature_file", ""),
            status=status,
            error_message=error
        )
        result.signatures.append(sig_info)
    
    return result


def list_signatures(package_path: str | Path) -> List[SignatureInfo]:
    """List all signatures on a package.
    
    Args:
        package_path: Path to .ycpkg package directory
        
    Returns:
        List of SignatureInfo for each signature
    """
    pkg_path = Path(package_path)
    manifest_path = pkg_path / "manifest.yaml"
    
    if not manifest_path.exists():
        return []
    
    with open(manifest_path, 'r', encoding='utf-8') as f:
        manifest = yaml.safe_load(f)
    
    signatures = manifest.get("signatures", [])
    result = []
    
    for sig_entry in signatures:
        try:
            method = SignatureMethod(sig_entry.get("method", "gpg"))
        except ValueError:
            method = SignatureMethod.GPG
            
        sig_info = SignatureInfo(
            signer=sig_entry.get("signer", "unknown"),
            method=method,
            key_id=sig_entry.get("key_id", "unknown"),
            timestamp=sig_entry.get("timestamp", ""),
            signature_file=sig_entry.get("signature_file", ""),
        )
        result.append(sig_info)
    
    return result


__all__ = [
    "SignatureMethod",
    "VerificationStatus", 
    "SignatureInfo",
    "VerificationResult",
    "SigningError",
    "VerificationError",
    "sign_package",
    "verify_package",
    "list_signatures",
]
