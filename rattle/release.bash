# SPDX-License-Identifier: MIT OR Apache-2.0
# Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

# Sourced by helioxide so packaging holds the build lock through the last comparison.
release_error() {
    echo "$1" >&2
    exit 1
}

prepare_release() {
    local number='(0|[1-9][0-9]*)'
    version=$(awk '/^## \[[0-9]/ {
        if (NF == 4 && $3 == "-") print substr($2, 2, length($2)-2)
        exit
    }' CHANGELOG.md)
    [[ $version =~ ^$number\.$number\.$number-(alpha|beta|rc)\.$number$ ]] ||
        release_error "Expected a numbered Rattle prerelease in CHANGELOG.md."
    title="Helioxide Rattle v$version"
    tag="rattle-v$version"
    archive="helioxide-rattle-$version-x86_64-v3-linux.tar.gz"
    notes=$(awk -v key="[$version]" '
        /^## / { if (found) exit; found = $2 == key; next }
        /^\[.*\]: / { exit }
        found && (started || NF) { print; started = 1 }
    ' CHANGELOG.md)
    [[ -n $notes ]] || release_error "Missing release notes for $tag."
    if [[ $1 == notes ]]; then
        printf '%s\n' "$notes"
        exit 0
    fi
    if [[ ${GITHUB_REF_TYPE:-} == tag && ${GITHUB_REF_NAME:-} != "$tag" ]]; then
        release_error "Expected tag $tag for this changelog."
    fi
    if [[ $1 == publish ]]; then
        revision=$(git rev-parse HEAD)
        git verify-commit "$revision"
        require_clean_release
    fi
}

require_clean_release() {
    local changes
    changes=$(git status --porcelain --untracked-files=normal)
    [[ $(git rev-parse HEAD) == "$revision" && -z $changes ]] ||
        release_error "Publish from a clean checkout of the signed revision."
}

check_release_tag() {
    [[ $(git cat-file -t "refs/tags/$tag") == tag &&
        $(git rev-parse "refs/tags/$tag^{commit}") == "$1" &&
        $(git tag -l --format='%(contents:body)' "$tag") == "$(<dist/SHA256SUMS)" ]] ||
        release_error "The release tag does not match the revision and archive."
}

package_release() (
    local toolchain=$1 name=${archive%.tar.gz} work
    mkdir -p dist
    work=$(mktemp -d "$PWD/dist/.release.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    mkdir -p "$work/$name/licenses"
    install -m 755 bazel-bin/cli/sun "$work/$name/helioxide-rattle"
    install -m 644 ../LICENSE-{APACHE,MIT} "$work/$name/"
    printf '# %s\n\n%s\n' "$title" "$notes" > "$work/$name/README.md"
    (
        cd "$toolchain" || exit
        cp --parents LICENSE NOTICE rattle/NOTICE "$work/$name/licenses/"
        find rattle/library -type f -path '*/third_party/*' \
            \( -name 'LICENSE*' -o -name UNLICENSE -o -name COPYRIGHT -o -name COPYING -o -name AUTHORS \) \
            -exec cp --parents -t "$work/$name/licenses/" {} +
    )
    tar --sort=name --format=gnu --mtime=@0 --owner=0 --group=0 --numeric-owner \
        --mode='u+rwX,go+rX,go-w,a-st' -C "$work" -cf - "$name" | gzip -n -9 > "$work/$archive"
    (
        cd "$work" || exit
        sha256sum "$archive" > SHA256SUMS
        mkdir unpacked
        tar -xzf "$archive" -C unpacked
    )
    cmp "$work/unpacked/$name/helioxide-rattle" bazel-bin/cli/sun.verdict
    "$work/unpacked/$name/helioxide-rattle" > /dev/null
    mv "$work/$archive" "$work/SHA256SUMS" dist/
    (cd dist && sha256sum -c SHA256SUMS)
    if [[ ${GITHUB_REF_TYPE:-} == tag ]]; then
        check_release_tag "$(git rev-parse HEAD)"
    fi
)

publish_release() {
    require_clean_release
    if ! git show-ref --verify --quiet "refs/tags/$tag"; then
        git tag -s "$tag" "$revision" -m "$title" -m "$(<dist/SHA256SUMS)"
    fi
    git verify-tag "$tag"
    check_release_tag "$revision"
    git push origin "refs/tags/$tag"
    gh release create "$tag" dist/"$archive" dist/SHA256SUMS --verify-tag --target "$revision" \
        --prerelease --latest=false --title "$title" --notes "$notes"
}
