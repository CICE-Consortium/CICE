#!/usr/bin/env python3
import argparse
import os
import re
import subprocess
import sys
import tempfile


def get_submodule_url_from_content(gitmodules_content: str, sub_path: str) -> str:
    """Extracts the exact URL for a submodule path from .gitmodules text using a safe temp file."""
    if not gitmodules_content.strip():
        return ""

    with tempfile.NamedTemporaryFile(mode="w", suffix=".gitmodules", delete=True) as tmp:
        tmp.write(gitmodules_content)
        tmp.flush()

        name_cmd = subprocess.run(
            ["git", "config", "--file", tmp.name, "--get-regexp", r"^submodule\..*\.path$"],
            capture_output=True,
            text=True,
        )
        for line in name_cmd.stdout.splitlines():
            if line.strip().endswith(f" {sub_path}"):
                internal_key = line.split(".path")[0]
                url_cmd = subprocess.run(
                    ["git", "config", "--file", tmp.name, f"{internal_key}.url"],
                    capture_output=True,
                    text=True,
                )
                return url_cmd.stdout.strip()

    return ""


def get_changed_lines(repo_path: str, diff_args: list[str], path_prefix: str = "") -> dict[str, set[int]]:
    """Recursively parses diffs, traversing nested submodules and fork URL changes."""
    cmd = ["git", "-C", repo_path, "diff", "--unified=0"] + diff_args
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"⚠️ GIT DIFF ERROR in '{repo_path}': {result.stderr.strip()}")
        if repo_path == ".":
            sys.exit(1)

    changed: dict[str, set[int]] = {}
    current_file = None
    old_hash = ""

    for line in result.stdout.splitlines():
        if line.startswith("+++ b/"):
            current_file = line[6:]
            changed.setdefault(f"{path_prefix}{current_file}", set())

        elif line.startswith("@@ ") and current_file:
            m = re.search(r"\+([0-9]+)(?:,([0-9]+))?", line)
            if m:
                start = int(m.group(1))
                count = int(m.group(2)) if m.group(2) is not None else 1
                for i in range(start, start + count):
                    changed[f"{path_prefix}{current_file}"].add(i)

        # Submodule updates
        elif line.startswith("-Subproject commit "):
            old_hash = line.split()[2]
        elif line.startswith("+Subproject commit ") and current_file and old_hash:
            new_hash = line.split()[2]
            sub_name = current_file
            sub_path_full = os.path.join(repo_path, sub_name) if repo_path != "." else sub_name

            print(f"📦 Traversing nested submodule: '{path_prefix}{sub_name}'...")

            init_cmd = subprocess.run(
                ["git", "-C", repo_path, "submodule", "update", "--init", sub_name],
                capture_output=True,
                text=True,
            )
            if init_cmd.returncode != 0:
                print(f"   ⚠️ Submodule Init failed: {init_cmd.stderr.strip()}")

            if len(diff_args) == 2:
                parent_old_ref, parent_new_ref = diff_args[0], diff_args[1]
            else:
                parent_old_ref = diff_args[0].split("...")[0] if "..." in diff_args[0] else "HEAD"
                parent_new_ref = "HEAD"

            old_gm = subprocess.run(
                ["git", "-C", repo_path, "show", f"{parent_old_ref}:.gitmodules"],
                capture_output=True,
                text=True,
            )
            old_url = get_submodule_url_from_content(old_gm.stdout, sub_name) if old_gm.returncode == 0 else ""

            new_gm = subprocess.run(
                ["git", "-C", repo_path, "show", f"{parent_new_ref}:.gitmodules"],
                capture_output=True,
                text=True,
            )
            new_url = get_submodule_url_from_content(new_gm.stdout, sub_name) if new_gm.returncode == 0 else ""

            for label, url, commit_hash, ref_ns in [
                ("old", old_url, old_hash, "temp_old"),
                ("new", new_url, new_hash, "temp_new"),
            ]:
                if url:
                    print(f"   ⬇️ Fetching {label} hash {commit_hash[:7]} from {url}")
                    fetch = subprocess.run(
                        ["git", "-C", sub_path_full, "fetch", url, commit_hash],
                        capture_output=True,
                        text=True,
                    )
                    if fetch.returncode != 0:
                        print(f"
