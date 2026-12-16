"""Package signatures: a package changed after signing never verifies, and
only a signer the verifier trusts makes it VALID.

Until 1.2.0, SSH verification returned VALID_UNTRUSTED without checking
anything when no ``allowed_signers`` file was given, and mapped most
failures to VALID_UNTRUSTED when one was, so a tampered package was never
reported INVALID.
"""

import shutil
import subprocess
import warnings

import pytest

from yapcad.geom3d_util import prism
from yapcad.package import (create_package_from_entities, sign_package,
                            verify_package)
from yapcad.package.signing import VerificationStatus as Status

needs_ssh = pytest.mark.skipif(shutil.which("ssh-keygen") is None,
                               reason="ssh-keygen not installed")
needs_gpg = pytest.mark.skipif(shutil.which("gpg") is None,
                               reason="gpg not installed")


def _package(tmp_path):
    pkg = tmp_path / "part.ycpkg"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        create_package_from_entities([prism(1, 1, 1)], pkg, name="demo",
                                     version="1.0")
    return pkg


def _tamper(pkg):
    manifest = pkg / "manifest.yaml"
    text = manifest.read_text()
    assert "name: demo" in text
    manifest.write_text(text.replace("name: demo", "name: evil"))


def _ssh_key(tmp_path, name, comment):
    key = tmp_path / name
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-C",
                    comment, "-f", str(key)], check=True)
    return key


def _signers(tmp_path, name, line):
    path = tmp_path / name
    path.write_text(line)
    return path


def _status(pkg, **kw):
    (sig,) = verify_package(pkg, **kw).signatures
    return sig


@needs_ssh
class TestSSH:

    @pytest.fixture
    def signed(self, tmp_path):
        pkg = _package(tmp_path)
        key = _ssh_key(tmp_path, "key", "tester@example.com")
        sign_package(pkg, method="ssh", key_path=key)
        pub = key.with_suffix(".pub").read_text()
        other = _ssh_key(tmp_path, "other", "other@example.com")
        files = {
            "signer": _signers(tmp_path, "signer",
                               "tester@example.com " + pub),
            "git-only": _signers(tmp_path, "git",
                                 'tester@example.com namespaces="git" '
                                 + pub),
            "other-key": _signers(tmp_path, "other",
                                  "tester@example.com "
                                  + other.with_suffix(".pub").read_text()),
        }
        return pkg, files

    def test_a_trusted_signer_is_valid(self, signed):
        pkg, files = signed
        sig = _status(pkg, allowed_signers=files["signer"])
        assert sig.status is Status.VALID
        assert sig.signer == "tester@example.com"
        assert verify_package(pkg, allowed_signers=files["signer"]).is_valid

    @pytest.mark.parametrize("which", [None, "missing", "git-only",
                                       "other-key"])
    def test_a_matching_signature_from_someone_not_trusted_is_untrusted(
            self, signed, tmp_path, which):
        pkg, files = signed
        allowed = (None if which is None else
                   tmp_path / "nope" if which == "missing" else files[which])
        sig = _status(pkg, allowed_signers=allowed)
        assert sig.status is Status.VALID_UNTRUSTED
        assert sig.error_message
        assert not verify_package(pkg, allowed_signers=allowed).is_valid

    @pytest.mark.parametrize("which", [None, "signer", "git-only",
                                       "other-key"])
    def test_a_tampered_package_is_invalid_whoever_is_trusted(
            self, signed, which):
        pkg, files = signed
        _tamper(pkg)
        allowed = None if which is None else files[which]
        result = verify_package(pkg, allowed_signers=allowed)
        assert result.signatures[0].status is Status.INVALID
        assert result.overall_status is Status.INVALID
        assert not result.is_valid

    def test_a_home_relative_allowed_signers_path_is_expanded(
            self, signed, monkeypatch):
        pkg, files = signed
        monkeypatch.setenv("HOME", str(files["signer"].parent))
        assert _status(pkg, allowed_signers="~/signer").status is Status.VALID

    def test_the_claimed_signer_is_not_taken_on_trust(self, signed):
        # The signatures section is outside what is signed, so anyone can
        # rewrite the signer it names; a trusted result names the principal
        # whose key made the signature instead.
        pkg, files = signed
        manifest = pkg / "manifest.yaml"
        manifest.write_text(manifest.read_text().replace(
            "signer: tester@example.com", "signer: ceo@example.com"))
        sig = _status(pkg, allowed_signers=files["signer"])
        assert sig.status is Status.VALID
        assert sig.signer == "tester@example.com"


@needs_gpg
class TestGPG:

    @pytest.fixture
    def gpg_home(self, tmp_path, monkeypatch):
        home = tmp_path / "gnupg"
        home.mkdir(mode=0o700)
        monkeypatch.setenv("GNUPGHOME", str(home))
        subprocess.run(["gpg", "--batch", "--passphrase", "",
                        "--quick-gen-key", "Tester <tester@example.com>",
                        "ed25519", "sign", "never"],
                       check=True, capture_output=True)
        return home

    def test_a_key_the_keyring_trusts_is_valid(self, tmp_path, gpg_home):
        # A key generated in a keyring is ultimately trusted there.
        pkg = _package(tmp_path)
        sign_package(pkg, method="gpg")
        sig = _status(pkg)
        assert sig.status is Status.VALID, sig.error_message
        assert "tester@example.com" in sig.signer

    def test_a_tampered_package_is_invalid(self, tmp_path, gpg_home):
        pkg = _package(tmp_path)
        sign_package(pkg, method="gpg")
        _tamper(pkg)
        assert _status(pkg).status is Status.INVALID

    def test_an_imported_key_nobody_trusts_is_untrusted(
            self, tmp_path, gpg_home, monkeypatch):
        pkg = _package(tmp_path)
        sign_package(pkg, method="gpg")
        public = subprocess.run(["gpg", "--armor", "--export"], check=True,
                                capture_output=True).stdout
        verifier = tmp_path / "verifier"
        verifier.mkdir(mode=0o700)
        monkeypatch.setenv("GNUPGHOME", str(verifier))
        subprocess.run(["gpg", "--batch", "--import"], input=public,
                       check=True, capture_output=True)
        assert _status(pkg).status is Status.VALID_UNTRUSTED

    def test_a_signature_whose_key_is_unknown_is_an_error(
            self, tmp_path, gpg_home, monkeypatch):
        # Nothing was checked, so it is not "valid but untrusted".
        pkg = _package(tmp_path)
        sign_package(pkg, method="gpg")
        empty = tmp_path / "empty"
        empty.mkdir(mode=0o700)
        monkeypatch.setenv("GNUPGHOME", str(empty))
        assert _status(pkg).status is Status.ERROR
