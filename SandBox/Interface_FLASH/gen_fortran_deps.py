#!/usr/bin/env python3
"""Portable Fortran USE/INCLUDE dependency generator and .mod sync helper.

Used by Makefile.Flash for safe, fast incremental builds (including Cray CCE
with -h ipa1/modinline, where .mod files embed inlined procedure bodies).

Modes:
  1. --git-stamp <file> --git-info <string>
     Write <string> to <file> only when the content changes (preserving mtime).
  2. --output <deps.mk> --modcache <dir> --srccache <dir> --vpath <vpath> --inc <flags> --objs <objs>
     Scan all active OBJS sources (and recursively any #include/INCLUDE files),
     remove stale .o/.modcache/.srccache artifacts not in OBJS, delete any
     existing .o whose SHA-256 content hash (source + headers + external .mod
     files) differs from .srccache/<obj>.sha256 (closing older-mtime traps such
     as cp -p, tar xf, git checkout, or filesystem clock skew), and emit
     content-stamped .modcache/<mod>.mod rules so consumers recompile if and
     only if a used .mod changes bytes (including CCE -h modinline changes).
  3. --sync-mods <incdir> --srccache <dir> --vpath <vpath> --inc <flags> --objs <objs>
     Copy only changed active .mod files into <incdir> (preserving mtimes of
     unchanged modules), remove stale .mod files no longer produced by OBJS,
     and record current SHA-256 content hashes in .srccache/<obj>.sha256 after
     a successful build.
"""

import argparse
import filecmp
import hashlib
import os
import re
import shutil
import sys

INTRINSIC_MODS = frozenset([
    "iso_c_binding",
    "iso_fortran_env",
    "ieee_arithmetic",
    "ieee_exceptions",
    "ieee_features",
    "omp_lib",
    "omp_lib_kinds",
    "openacc",
])

MODULE_DEF_RE = re.compile(
    r"^\s*module\s+(?!procedure\b|subroutine\b|function\b|pure\b|elemental\b|recursive\b|impure\b)"
    r"([a-zA-Z][a-zA-Z0-9_]*)\b",
    re.IGNORECASE,
)

SUBMODULE_RE = re.compile(
    r"^\s*submodule\s*\(\s*([a-zA-Z][a-zA-Z0-9_]*)(?:\s*:\s*([a-zA-Z][a-zA-Z0-9_]*))?\s*\)",
    re.IGNORECASE,
)

USE_RE = re.compile(
    r"^\s*use\b(?:\s*,\s*(intrinsic|non_intrinsic))?\s*(?:::\s*)?([a-zA-Z][a-zA-Z0-9_]*)\b",
    re.IGNORECASE,
)

CPP_INCLUDE_RE = re.compile(r'^\s*#\s*include\s*["<]([^">]+)[">]')
FTN_INCLUDE_RE = re.compile(r"""^\s*include\s+['"]([^'"]+)['"]""", re.IGNORECASE)

SOURCE_EXTS = (".F90", ".f90", ".F", ".f", ".F95", ".f95")


def strip_fortran_comment(line, fixed_form):
    if fixed_form and line and line[0] in ("c", "C", "*"):
        return ""
    in_single = False
    in_double = False
    for idx, ch in enumerate(line):
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == "!" and not in_single and not in_double:
            return line[:idx]
    return line


def parse_vpath(vpath_str):
    dirs = ["."]
    for chunk in vpath_str.split(":"):
        for token in chunk.split():
            token = token.strip()
            if token and token not in dirs:
                dirs.append(token)
    return dirs


def parse_inc_dirs(inc_str):
    dirs = []
    tokens = inc_str.split()
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if tok == "-I" and i + 1 < len(tokens):
            d = tokens[i + 1]
            if d and d not in dirs:
                dirs.append(d)
            i += 2
            continue
        if tok.startswith("-I") and len(tok) > 2:
            d = tok[2:]
            if d and d not in dirs:
                dirs.append(d)
        i += 1
    return dirs


def find_source(obj_name, vpath_dirs):
    stem, _ = os.path.splitext(obj_name)
    for d in vpath_dirs:
        for ext in SOURCE_EXTS:
            cand = os.path.join(d, stem + ext) if d != "." else (stem + ext)
            if os.path.isfile(cand):
                return cand
    return None


def find_include(inc_name, src_dir, vpath_dirs, inc_dirs):
    search_dirs = []
    if src_dir:
        search_dirs.append(src_dir)
    for d in vpath_dirs + inc_dirs:
        if d not in search_dirs:
            search_dirs.append(d)
    for d in search_dirs:
        cand = os.path.join(d, inc_name) if d != "." else inc_name
        if os.path.isfile(cand):
            return os.path.normpath(cand)
    return None


def find_external_mod(mod_lower, inc_dirs):
    mod_upper = mod_lower.upper()
    candidates = (mod_lower + ".mod", mod_upper + ".mod", mod_upper + ".MOD")
    for d in inc_dirs:
        if not os.path.isdir(d):
            continue
        for fname in candidates:
            path = os.path.join(d, fname)
            if os.path.isfile(path):
                return os.path.normpath(path)
    return None


def scan_file(path, vpath_dirs, inc_dirs, visited=None):
    if visited is None:
        visited = set()
    norm = os.path.normpath(path)
    if norm in visited:
        return set(), set(), set()
    visited.add(norm)

    fixed_form = os.path.splitext(path)[1] in (".f", ".F")
    defined = set()
    used = set()
    headers = set()
    src_dir = os.path.dirname(path) or "."

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for raw_line in f:
            m_cpp = CPP_INCLUDE_RE.match(raw_line)
            if m_cpp:
                hdr = find_include(m_cpp.group(1), src_dir, vpath_dirs, inc_dirs)
                if hdr:
                    headers.add(hdr)
                    d2, u2, h2 = scan_file(hdr, vpath_dirs, inc_dirs, visited)
                    defined.update(d2)
                    used.update(u2)
                    headers.update(h2)
                continue

            line = strip_fortran_comment(raw_line, fixed_form)
            if not line.strip():
                continue

            m_inc = FTN_INCLUDE_RE.match(line)
            if m_inc:
                hdr = find_include(m_inc.group(1), src_dir, vpath_dirs, inc_dirs)
                if hdr:
                    headers.add(hdr)
                    d2, u2, h2 = scan_file(hdr, vpath_dirs, inc_dirs, visited)
                    defined.update(d2)
                    used.update(u2)
                    headers.update(h2)
                continue

            m_mod = MODULE_DEF_RE.match(line)
            if m_mod:
                defined.add(m_mod.group(1).lower())
                continue

            m_sub = SUBMODULE_RE.match(line)
            if m_sub:
                used.add(m_sub.group(1).lower())
                if m_sub.group(2):
                    used.add(m_sub.group(2).lower())
                continue

            m_use = USE_RE.match(line)
            if m_use:
                nature = (m_use.group(1) or "").lower()
                mod_name = m_use.group(2).lower()
                if nature == "intrinsic" or mod_name in INTRINSIC_MODS:
                    continue
                used.add(mod_name)

    return defined, used, headers


def write_if_changed(path, content):
    if os.path.isfile(path):
        with open(path, "r", encoding="utf-8", errors="ignore") as f:
            if f.read() == content:
                return False
    with open(path, "w", encoding="utf-8") as f:
        f.write(content)
    return True


def collect_active_modules(objs, vpath_dirs, inc_dirs):
    obj_sources = {}
    mod_owner = {}
    obj_uses = {}
    obj_headers = {}

    for obj in objs:
        src = find_source(obj, vpath_dirs)
        if src is None:
            sys.stderr.write("ERROR: Source file not found for object '%s' in VPATH %s\n" % (obj, vpath_dirs))
            sys.exit(1)
        obj_sources[obj] = src
        defined, used, headers = scan_file(src, vpath_dirs, inc_dirs)
        for m in defined:
            if m in mod_owner and mod_owner[m] != obj:
                sys.stderr.write(
                    "ERROR: Duplicate module '%s' defined in both %s and %s\n"
                    % (m, mod_owner[m], obj)
                )
                sys.exit(1)
            mod_owner[m] = obj
        obj_uses[obj] = used
        obj_headers[obj] = headers

    return obj_sources, mod_owner, obj_uses, obj_headers


def compute_obj_content_hash(src, headers, ext_mods):
    h = hashlib.sha256()
    files = (
        [os.path.normpath(src)]
        + sorted(os.path.normpath(p) for p in headers)
        + sorted(os.path.normpath(p) for p in ext_mods)
    )
    for path in files:
        h.update(path.encode("utf-8", "replace") + b"\0")
        with open(path, "rb") as f:
            while True:
                chunk = f.read(65536)
                if not chunk:
                    break
                h.update(chunk)
        h.update(b"\0")
    return h.hexdigest()


def resolve_external_mods(objs, mod_owner, obj_uses, inc_dirs):
    obj_ext_mods = {}
    for obj in objs:
        ext_list = []
        for m in sorted(obj_uses[obj]):
            if m not in mod_owner:
                ext_mod = find_external_mod(m, inc_dirs)
                if ext_mod:
                    ext_list.append(ext_mod)
        obj_ext_mods[obj] = ext_list
    return obj_ext_mods


def generate_deps(args):
    objs = [tok for tok in args.objs.split() if tok]
    vpath_dirs = parse_vpath(args.vpath)
    inc_dirs = parse_inc_dirs(args.inc)
    modcache = args.modcache
    srccache = args.srccache

    obj_sources, mod_owner, obj_uses, obj_headers = collect_active_modules(
        objs, vpath_dirs, inc_dirs
    )
    obj_ext_mods = resolve_external_mods(objs, mod_owner, obj_uses, inc_dirs)

    # Remove stale .o files not in the active OBJS list.
    active_objs = set(objs)
    for entry in os.listdir("."):
        if entry.endswith(".o") and entry not in active_objs:
            try:
                os.remove(entry)
            except OSError:
                pass

    # Content-hash guard: delete any existing .o whose source/header/external-.mod
    # SHA-256 differs from the hash recorded after the last successful build.
    # This makes incremental builds immune to older-mtime file copies (cp -p,
    # tar xf, git checkout, or parallel-filesystem clock skew).
    for obj in objs:
        if not os.path.isfile(obj):
            continue
        cur_hash = compute_obj_content_hash(
            obj_sources[obj], obj_headers[obj], obj_ext_mods[obj]
        )
        hash_path = os.path.join(srccache, obj + ".sha256")
        cached_hash = None
        if os.path.isfile(hash_path):
            try:
                with open(hash_path, "r", encoding="utf-8", errors="ignore") as f:
                    cached_hash = f.read().strip()
            except OSError:
                cached_hash = None
        if cached_hash != cur_hash:
            try:
                os.remove(obj)
            except OSError:
                pass

    # Remove stale .srccache stamps for objects no longer in active OBJS.
    if os.path.isdir(srccache):
        active_hashes = set(obj + ".sha256" for obj in active_objs)
        for entry in os.listdir(srccache):
            if entry.endswith(".sha256") and entry not in active_hashes:
                try:
                    os.remove(os.path.join(srccache, entry))
                except OSError:
                    pass

    # Remove stale .modcache stamps for modules no longer in active OBJS.
    if os.path.isdir(modcache):
        active_stamps = set(m + ".mod" for m in mod_owner)
        for entry in os.listdir(modcache):
            if entry.endswith(".mod") and entry not in active_stamps:
                try:
                    os.remove(os.path.join(modcache, entry))
                except OSError:
                    pass

    lines = [
        "# Auto-generated by gen_fortran_deps.py -- do not edit manually.",
        "",
    ]

    for m in sorted(mod_owner.keys()):
        owner = mod_owner[m]
        stamp = "%s/%s.mod" % (modcache, m)
        m_up = m.upper()
        lines.append("%s: %s" % (stamp, owner))
        lines.append("\t@mkdir -p %s" % modcache)
        lines.append(
            '\t@if [ -f "%s.mod" ]; then src="%s.mod"; '
            'elif [ -f "%s.mod" ]; then src="%s.mod"; '
            'elif [ -f "%s.MOD" ]; then src="%s.MOD"; else src=""; fi; \\'
            % (m, m, m_up, m_up, m_up, m_up)
        )
        lines.append(
            '\tif [ -n "$$src" ]; then '
            'if [ ! -f "$@" ] || ! cmp -s "$$src" "$@"; then cp "$$src" "$@"; fi; '
            'else echo "ERROR: Expected module file %s.mod not produced by $<" >&2; exit 1; fi'
            % m
        )
        lines.append("")

    for obj in objs:
        deps = [obj_sources[obj]]
        for hdr in sorted(obj_headers[obj]):
            deps.append(hdr)
        for m in sorted(obj_uses[obj]):
            if m in mod_owner and mod_owner[m] != obj:
                deps.append("%s/%s.mod" % (modcache, m))
        for ext_mod in obj_ext_mods[obj]:
            deps.append(ext_mod)
        if args.git_stamp_obj and obj == args.git_stamp_obj and args.git_stamp_file:
            deps.append(args.git_stamp_file)
        lines.append("%s: %s" % (obj, " ".join(deps)))

    lines.append("")
    write_if_changed(args.output, "\n".join(lines))
    sys.stdout.write("OK\n")


def sync_mods(args):
    objs = [tok for tok in args.objs.split() if tok]
    vpath_dirs = parse_vpath(args.vpath)
    inc_dirs = parse_inc_dirs(args.inc)
    srccache = args.srccache
    obj_sources, mod_owner, obj_uses, obj_headers = collect_active_modules(
        objs, vpath_dirs, inc_dirs
    )
    obj_ext_mods = resolve_external_mods(objs, mod_owner, obj_uses, inc_dirs)

    dst_dir = args.sync_mods
    if not os.path.isdir(dst_dir):
        os.makedirs(dst_dir)

    active_basenames = set()
    for m in sorted(mod_owner.keys()):
        m_up = m.upper()
        src = None
        for cand in (m + ".mod", m_up + ".mod", m_up + ".MOD"):
            if os.path.isfile(cand):
                src = cand
                break
        if src is None:
            sys.stderr.write("ERROR: Missing module file for '%s' during sync\n" % m)
            sys.exit(1)
        active_basenames.add(src)
        dst = os.path.join(dst_dir, src)
        if (not os.path.isfile(dst)) or (not filecmp.cmp(src, dst, shallow=False)):
            shutil.copyfile(src, dst)

    # Remove stale .mod/.MOD files in dst_dir that are no longer produced.
    for entry in os.listdir(dst_dir):
        if entry.lower().endswith(".mod") and entry not in active_basenames:
            try:
                os.remove(os.path.join(dst_dir, entry))
            except OSError:
                pass

    # Record content hashes only after the full library build succeeded.
    if not os.path.isdir(srccache):
        os.makedirs(srccache)
    active_hashes = set()
    for obj in objs:
        cur_hash = compute_obj_content_hash(
            obj_sources[obj], obj_headers[obj], obj_ext_mods[obj]
        )
        fname = obj + ".sha256"
        active_hashes.add(fname)
        write_if_changed(os.path.join(srccache, fname), cur_hash + "\n")
    for entry in os.listdir(srccache):
        if entry.endswith(".sha256") and entry not in active_hashes:
            try:
                os.remove(os.path.join(srccache, entry))
            except OSError:
                pass


def main():
    parser = argparse.ArgumentParser(description="Fortran incremental dependency helper")
    parser.add_argument("--git-stamp", default="", help="Path to git stamp file to update")
    parser.add_argument("--git-info", default="", help="Git metadata string")
    parser.add_argument("--output", default="", help="Output makefile dependency path")
    parser.add_argument("--modcache", default=".modcache", help="Module content-stamp dir")
    parser.add_argument("--srccache", default=".srccache", help="Source content-hash cache dir")
    parser.add_argument("--vpath", default="", help="VPATH string")
    parser.add_argument("--inc", default="", help="Compiler flags containing -I dirs")
    parser.add_argument("--objs", default="", help="Whitespace-separated object list")
    parser.add_argument("--git-stamp-obj", default="", help="Object depending on git stamp")
    parser.add_argument("--git-stamp-file", default="", help="Git stamp file path")
    parser.add_argument("--sync-mods", default="", help="Sync changed active .mod files to dir")
    args = parser.parse_args()

    if args.git_stamp:
        write_if_changed(args.git_stamp, args.git_info + "\n")
        sys.stdout.write("OK\n")
        return

    if args.sync_mods:
        sync_mods(args)
        return

    if args.output:
        generate_deps(args)
        return

    parser.print_help(sys.stderr)
    sys.exit(2)


if __name__ == "__main__":
    main()
