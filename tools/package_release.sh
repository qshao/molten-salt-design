#!/usr/bin/env bash
# Export one committed main branch. Keep all release files outside the checkout.
set -euo pipefail
cd "$(dirname "$0")/.."
root=$(pwd -P)
if [[ $# != 1 || ! -d .git ]]; then
    echo "Run from a Git checkout with a new destination, e.g. bash tools/package_release.sh ../release" >&2
    exit 2
fi
dest=$(realpath -m -- "$1")
if [[ "$dest/" == "$root/"* || -e "$dest" || -L "$dest" ]]; then
    echo "Choose a new directory outside the repository." >&2
    exit 2
fi
if [[ $(git branch --show-current) != main || -n $(git status --porcelain) ]]; then
    echo "Check out main and commit the intended files before packaging." >&2
    exit 1
fi
commit=$(git rev-parse HEAD)
git fsck --strict --no-dangling
make integrity
python tools/check_article.py
python tools/build_site.py --check
mkdir -- "$dest"
git archive --prefix=molten-salt-design/ --format=zip \
    -o "$dest/molten-salt-design.zip" "$commit"
git bundle create "$dest/molten-salt-design.bundle" HEAD refs/heads/main
git bundle verify "$dest/molten-salt-design.bundle"
python tools/pack_paper.py "$dest/molten-salt-article.zip"
cd "$dest"
git bundle list-heads molten-salt-design.bundle | grep -Fx "$commit refs/heads/main"
unzip -tq molten-salt-design.zip
unzip -tq molten-salt-article.zip
for pdf in manuscript supporting; do
    unzip -p molten-salt-design.zip "molten-salt-design/paper/$pdf.pdf" | cmp - "$root/paper/$pdf.pdf"
    unzip -p molten-salt-article.zip "$pdf.pdf" | cmp - "$root/paper/$pdf.pdf"
done
sha256sum molten-salt-design.zip molten-salt-design.bundle molten-salt-article.zip > molten-salt-release.sha256
sha256sum -c molten-salt-release.sha256
printf 'Packaged %s in %s\n' "$commit" "$dest"
