#!/usr/bin/env bash
# Builds of hesjc for Windows, Linux and macOS. Git bash on Windows, any folder:
#   bash tools/build.sh quick              # development: --profile quick, both platforms at the same time, no package
#   bash tools/build.sh release            # release: full compile, both platforms at the same time, packages in dist/
#   bash tools/build.sh <mode> windows     # one platform (windows | linux | macos); macos only when named: a universal program
#                                          # (Apple silicon and Intel), cross-compiled, never run by this script
# Both platforms of one call carry the same build number (BUILD_NO + 1, pinned through HESJC_BUILD_NO, written back at the end).
# The Linux build has its own target folder (target/zig) so that the two builds do not wait for each other's cargo lock; its release
# binary is stripped of debug info (the Windows one keeps it in the .pdb, which is not packaged).
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-}
[[ $mode == quick || $mode == release ]] || { echo "usage: bash tools/build.sh quick|release [windows] [linux] [macos]"; exit 1; }
shift
platforms=("$@")
[[ ${#platforms[@]} -gt 0 ]] || platforms=(windows linux)

version=$(sed -n '/^\[workspace.package\]/,/^\[/s/^version *= *"\(.*\)"/\1/p' Cargo.toml)
build=$(( $(tr -d '[:space:]' < crates/hesjc_cli/BUILD_NO) + 1 ))
version=${version%.*}.$build   # <major>.<minor> of Cargo.toml, then the build
export HESJC_BUILD_NO=$build
if [[ $mode == quick ]]; then prof=(--profile quick); pdir=quick; else prof=(--release); pdir=release; fi
LIN=x86_64-unknown-linux-gnu
MAC=universal2-apple-darwin
win_bin=target/$pdir
lin_bin=target/zig/$LIN/$pdir
mac_bin=target/zig_mac/$MAC/$pdir
mkdir -p dist
echo "hesjc $version, $mode: ${platforms[*]} (logs: dist/build_<platform>.log)"

# a release names no folder of the machine that built it: sources appear as /src, crates as /cargo, the toolchain as /rust
flags=""
if [[ $mode == release ]]; then
  native() { if command -v cygpath > /dev/null; then cygpath -w "$1"; else echo "$1"; fi; }
  flags="--remap-path-prefix=$(native "$(cd .. && pwd)")=/src --remap-path-prefix=$(native "${CARGO_HOME:-$HOME/.cargo}")=/cargo --remap-path-prefix=$(native "$(rustc --print sysroot)")=/rust"
fi

build_windows() { RUSTFLAGS="$flags${flags:+ -Clink-arg=/PDBALTPATH:%_PDB%}" cargo build "${prof[@]}" -p hesjc_cli; }
build_linux() {
  RUSTFLAGS="$flags" CARGO_TARGET_DIR=target/zig CARGO_PROFILE_RELEASE_STRIP=debuginfo \
    cargo zigbuild "${prof[@]}" -p hesjc_cli --target "$LIN.2.35"
}
# the linker itself leaves out the debug symbols (they name the object files of this machine): stripping after linking would break
# the signature that Apple silicon asks of every program. The linker's note about a missing xcrun is harmless, zig brings its own SDK
build_macos() {
  RUSTFLAGS="$flags -Clink-arg=-Wl,-S" CARGO_TARGET_DIR=target/zig_mac CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_STRIP=none \
    cargo zigbuild "${prof[@]}" -p hesjc_cli --target "$MAC"
}
pids=()
for p in "${platforms[@]}"; do
  case $p in
    windows) build_windows > dist/build_windows.log 2>&1 & pids+=("$p:$!") ;;
    linux) build_linux > dist/build_linux.log 2>&1 & pids+=("$p:$!") ;;
    macos) build_macos > dist/build_macos.log 2>&1 & pids+=("$p:$!") ;;
    *) echo "unknown platform $p (windows | linux | macos)"; exit 1 ;;
  esac
done
fail=0
for x in "${pids[@]}"; do
  if wait "${x#*:}"; then echo "${x%%:*}: built"; else echo "${x%%:*}: FAILED, see dist/build_${x%%:*}.log"; fail=1; fi
done
[[ $fail == 0 ]] || exit 1
for p in "${platforms[@]}"; do
  case $p in windows) f=$win_bin/hesjc.exe ;; linux) f=$lin_bin/hesjc ;; macos) f=$mac_bin/hesjc ;; esac
  grep -aqF "$version" "$f" || { echo "$f is not version $version"; exit 1; }
  if [[ $mode == release ]] && grep -aqiE "[\\/]($(basename "$HOME")|$(basename "$(cd .. && pwd)")[\\/]he(sjc|tools))[\\/]" "$f"; then echo "$f names a folder of this machine"; exit 1; fi
  echo "  $f"
done
echo "$build" > crates/hesjc_cli/BUILD_NO
[[ $mode == release ]] || exit 0

# ── release packages ─────────────────────────────────────────────────────────
# a release is a tag <major>.<minor>; the build number only tells one compilation from another and is not part of the names
name="hesjc-${version%.*}"
tmpl=""
python tools/notices.py > dist/THIRD-PARTY.txt
[[ -x $win_bin/hesjc.exe ]] && "$win_bin/hesjc.exe" --version | grep -qF "$version" && tmpl=$win_bin/hesjc.exe
stage() { # <folder> <binaries...>: binaries + README, licenses + the hesjc: section template
  local d=$1; shift
  rm -rf "$d"; mkdir -p "$d"
  cp "$@" "$d/"
  cp Readme.md LICENSE dist/THIRD-PARTY.txt "$d/"
  if [[ -n $tmpl ]]; then
    "$tmpl" docs template -o "$d/template.hesjc.yml" >/dev/null
  fi
  printf 'hesjc %s
Start with Readme.md.
' "$version" > "$d/VERSION.txt"
}
for p in "${platforms[@]}"; do
  if [[ $p == windows ]]; then
    d="dist/${name}-windows-x86_64"
    stage "$d" "$win_bin/hesjc.exe"
    rm -f "$d.zip"
    (cd dist && /c/Windows/System32/tar.exe -a -c -f "${name}-windows-x86_64.zip" "${name}-windows-x86_64")
  else
    if [[ $p == linux ]]; then sys=linux-x86_64 f=$lin_bin/hesjc; else sys=macos-universal f=$mac_bin/hesjc; fi
    d="dist/${name}-$sys"
    stage "$d" "$f"
    rm -f "$d.tar.gz"
    # chmod has no effect on Windows file systems, so the mode is set in the archive
    tar -C dist --mode=755 -czf "$d.tar.gz" "${name}-$sys"
  fi
done
(cd dist && sha256sum "${name}"-*.zip "${name}"-*.tar.gz 2>/dev/null > "${name}.sha256" || true)
ls -la dist | grep "$name"
