#!/usr/bin/env python3
"""Replace tip names in a Newick tree with readable labels from a 2-column TSV (id<TAB>label)."""
import argparse
import re


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tree", required=True)
    p.add_argument("--labels", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    labels = {}
    with open(a.labels) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and not line.startswith("#"):
                labels[parts[0]] = parts[1]

    with open(a.tree) as fh:
        tree = fh.read().strip()

    def relabel(m):
        lab = labels.get(m.group(2))
        if lab is None:
            return m.group(0)
        return m.group(1) + "'" + lab.replace("'", "''") + "'"

    # Tip names directly follow '(' or ','; internal support values follow ')' and are untouched.
    new = re.sub(r"([(,])([^(),:;'\[\]]+)", relabel, tree)
    with open(a.out, "w") as fh:
        fh.write(new + "\n")


if __name__ == "__main__":
    main()
