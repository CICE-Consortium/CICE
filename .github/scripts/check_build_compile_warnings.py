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
            # Line format: submodule.cice.path CICE-interface/CICE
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
                        print(f"   ⚠️ Direct hash fetch failed. Falling back to branch fetch: {fetch.stderr.strip()}")
                        subprocess.run(
                            ["git", "-C", sub_path_full, "fetch", url, f"+refs/heads/*:refs/remotes/{ref_ns}/*"],
                            capture_output=True,
                        )

            sub_changed = get_changed_lines(sub_path_full, [old_hash, new_hash], f"{path_prefix}{sub_name}/")
            for filepath, lines in sub_changed.items():
                changed.setdefault(filepath, set()).update(lines)

            old_hash = ""

    return changed


def find_log_files(log_path: str, pattern: str) -> list[str]:
    """Accepts either a single log file or a directory to search recursively."""
    if os.path.isfile(log_path):
        return [log_path]

    log_files = []
    for root, _, files in os.walk(log_path):
        for file in files:
            if pattern in file:
                log_files.append(os.path.join(root, file))
    return sorted(log_files)


def normalize_source_path(raw_path: str, repo_root: str) -> str:
    """Strips Spack, UFS, CICE, or workspace prefixes to produce a repo-relative path."""
    cleaned = raw_path.strip()

    # Strip current repo root if present
    if cleaned.startswith(repo_root + os.sep):
        return cleaned[len(repo_root) + 1 :]

    for marker in [
        "spack-devpkg-ufs-weather-model/",
        "spack-src/",
        "ufs-weather-model/",
        "/cice/",
    ]:
        if marker in cleaned:
            cleaned = cleaned.split(marker)[-1]
            break

    return cleaned.lstrip("./")


def parse_build_logs(log_path: str, pattern: str, repo_root: str) -> list[dict]:
    """Parses GNU and Intel compiler warnings from build logs and deduplicates them."""
    log_files = find_log_files(log_path, pattern)
    print(f"🔍 Found {len(log_files)} build log file(s) to parse.")

    # Matches both absolute and relative paths:
    #   /abs/path/file.F90:123:45:
    #   relative/file.F90(123): warning #...
    #   ice_flux.F90:42:10:
    loc_re = re.compile(
        r"((?:/|[\w.\-/]*?)\.(?:F90|f90|F|f|c|cpp|h))(?::|\()([0-9]+)[:\)]",
        re.IGNORECASE,
    )

    warnings = []
    seen = set()

    def add_warning(file_path: str, line_num: int, msg: str):
        key = (file_path, line_num, msg)
        if key not in seen:
            seen.add(key)
            warnings.append({"file": file_path, "line": line_num, "msg": msg})

    for filepath in log_files:
        with open(filepath, "r", errors="replace") as f:
            current_file, current_line = None, None

            for line in f:
                loc_match = loc_re.search(line)
                if loc_match:
                    current_file = normalize_source_path(loc_match.group(1), repo_root)
                    current_line = int(loc_match.group(2))

                    # Intel (ifort/ifx) and single-line GNU warnings
                    if "warning" in line.lower():
                        add_warning(current_file, current_line, line.strip())
                        current_file, current_line = None, None
                    continue

                # Multiline GNU warnings (e.g., "Warning: Possible change...")
                if current_file and current_line and re.match(r"^[Ww]arning:", line.strip()):
                    add_warning(current_file, current_line, line.strip())
                    current_file, current_line = None, None

    return warnings


def match_warning_to_diff(warning: dict, changed_lines: dict[str, set[int]], basename_map: dict[str, list[str]]) -> str | None:
    """Matches a warning to a modified file+line, with basename fallback for staged builds (e.g., CICE compile/)."""
    w_file = warning["file"]
    w_line = warning["line"]

    # 1. Exact repo-relative path match
    if w_file in changed_lines and w_line in changed_lines[w_file]:
        return w_file

    # 2. Basename fallback (handles CICE copying/symlinking .F90 files into a compile/ dir)
    base = os.path.basename(w_file)
    for candidate in basename_map.get(base, []):
        if w_line in changed_lines[candidate]:
            return candidate

    return None


def write_step_summary(all_warnings: list[dict], new_warnings: list[dict]):
    """Writes a Markdown report to GITHUB_STEP_SUMMARY."""
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if not summary_path:
        return

    with open(summary_path, "a") as summary:
        summary.write("## 🛠️ Compiler Warnings Report\n\n")
        summary.write(f"- **Total Unique Warnings in Build:** {len(all_warnings)}\n")
        summary.write(f"- **New Warnings Introduced in PR:** {len(new_warnings)}\n\n")

        if new_warnings:
            summary.write("### ❌ New Warnings\n\n")
            summary.write("| File | Line | Message |\n")
            summary.write("| :--- | :--- | :--- |\n")
            for w in new_warnings:
                safe_msg = w["msg"].replace("|", "\\|")
                summary.write(f"| `{w['file']}` | {w['line']} | {safe_msg} |\n")
            summary.write("\n")

        summary.write("> *Download `all_compiler_warnings.txt` from the workflow artifacts to view the full legacy list.*\n")


def driver_check_build_warnings(log_path: str, base_branch: str, pattern: str):
    repo_root = os.path.realpath(os.getcwd())
    print(f"Checking diff against origin/{base_branch}...")

    changed_lines = get_changed_lines(".", [f"origin/{base_branch}...HEAD"])

    print("\n--- DEBUG: MODIFIED FILES DETECTED ---")
    if not changed_lines:
        print("No modified code files found in diff.")
    for f, lines in changed_lines.items():
        print(f"  - {f} ({len(lines)} lines modified)")
    print("--------------------------------------\n")

    # Build basename lookup for staged builds like CICE
    basename_map: dict[str, list[str]] = {}
    for f in changed_lines:
        basename_map.setdefault(os.path.basename(f), []).append(f)

    all_warnings = parse_build_logs(log_path, pattern, repo_root)

    with open("all_compiler_warnings.txt", "w") as f:
        for w in all_warnings:
            f.write(f"{w['file']}:{w['line']} {w['msg']}\n")

    new_warnings = []
    for w in all_warnings:
        matched_file = match_warning_to_diff(w, changed_lines, basename_map)
        if matched_file:
            new_warnings.append({"file": matched_file, "line": w["line"], "msg": w["msg"]})

    write_step_summary(all_warnings, new_warnings)

    if not new_warnings:
        print(f"Success! Build has {len(all_warnings)} unique legacy warnings, and ZERO new warnings.")
        sys.exit(0)

    print(f"FAILED: Found {len(new_warnings)} new warning(s) introduced in this PR!\n")
    for w in new_warnings:
        print(f"File: {w['file']} | Line: {w['line']}")
        print(f"Message: {w['msg']}\n")
        print(f"::error file={w['file']},line={w['line']}::{w['msg']}")

    sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check build logs for new compiler warnings in PR-modified lines.")
    parser.add_argument("log_path", help="Path to a single build log file or a directory containing build logs.")
    parser.add_argument(
        "--base",
        default=os.environ.get("GITHUB_BASE_REF", "develop"),
        help="Base branch to diff against (defaults to $GITHUB_BASE_REF or 'develop').",
    )
    parser.add_argument(
        "--pattern",
        default="build-out",
        help="Filename substring to match when log_path is a directory (default: 'build-out').",
    )
    args = parser.parse_args()

    driver_check_build_warnings(args.log_path, args.base, args.pattern)
