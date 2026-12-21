#!/usr/bin/env bash
# Run the notebooks of analyses/ and figures/ in the order of checks/run_order.txt; stops at the first failure.
#
#   checks/run_all.sh                  every notebook, from the annotated objects of the data bundle
#   checks/run_all.sh --figures-only   only figures/ (needs the results of a complete run)
#   checks/run_all.sh --from <nb>      start at this notebook, e.g. --from 40_neutrophil_states/06_pseudotime
#   checks/run_all.sh --list           print the notebooks that would run and exit
#   checks/run_all.sh --recompute      also rerun the slow steps (= INNWOP_RECOMPUTE=all)
#   checks/run_all.sh --build-objects  also run analyses/03_annotation (about 55 GB of memory)
#
# Run times go to results/run_times.csv (appended with --from). Slow steps: innwop.io.RECOMPUTABLE; notebooks with
# their own kernel: innwop.io.ENVIRONMENTS.

set -euo pipefail
cd "$(dirname "$0")/.."

figures_only=0
list=0
build=0
from=""
while [ $# -gt 0 ]; do
    case "$1" in
        --figures-only) figures_only=1 ;;
        --list) list=1 ;;
        --recompute) export INNWOP_RECOMPUTE=all ;;
        --build-objects) build=1 ;;
        --from)
            [ $# -ge 2 ] || { echo "--from needs a notebook" >&2; exit 2; }
            from="${2%.ipynb}"
            shift ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
    shift
done

case "$from" in 03_annotation/* | analyses/03_annotation/*) build=1 ;; esac

builds_objects() {
    case "$1" in analyses/03_annotation/*) return 0 ;; *) return 1 ;; esac
}

selected=""
left_out=""
started=1
[ -z "$from" ] || started=0
for nb in $(grep -v -e '^#' -e '^[[:space:]]*$' checks/run_order.txt); do
    case "$nb" in
        "$from.ipynb" | */"$from.ipynb") started=1 ;;
    esac
    if [ "$figures_only" = 1 ]; then
        case "$nb" in analyses/*) continue ;; esac
    fi
    if [ "$started" = 1 ]; then
        if [ "$build" = 0 ] && builds_objects "$nb"; then
            left_out="$left_out $nb"
        else
            selected="$selected $nb"
        fi
    fi
done
if [ "$started" = 0 ]; then
    echo "$from is not in checks/run_order.txt" >&2
    exit 2
fi

# lines "<notebook> <environment> recompute|always"
special=$(python -c '
import sys
import innwop as iw
for nb in sys.argv[1:]:
    name = nb.removeprefix("analyses/").removesuffix(".ipynb")
    if name in iw.io.RECOMPUTABLE and iw.io.recompute(name):
        print(nb, iw.io.RECOMPUTABLE[name], "recompute")
    elif name in iw.io.ENVIRONMENTS:
        print(nb, iw.io.ENVIRONMENTS[name], "always")
' $selected)
recomputed=$(echo "$special" | awk '$3 == "recompute"')
kernels=$(jupyter kernelspec list 2>/dev/null | awk 'NR > 1 {print $1}')

# kernel of the notebook's own environment, or empty for the active one
kernel_of() {
    echo "$special" | awk -v nb="$1" '$1 == nb && $2 != "innwop01" {print $2}'
}

installed() {
    echo "$kernels" | grep -qx "$1"
}

if [ "$list" = 1 ]; then
    for nb in $(grep -v -e '^#' -e '^[[:space:]]*$' checks/run_order.txt); do
        case " $selected $left_out " in *" $nb "*) ;; *) continue ;; esac
        kernel=$(kernel_of "$nb")
        if builds_objects "$nb"; then
            case " $left_out " in
                *" $nb "*) echo "$nb  [builds the objects, skipped: needs --build-objects]" ;;
                *) echo "$nb  [builds the objects]" ;;
            esac
        elif echo "$recomputed" | awk -v nb="$nb" '$1 == nb {found = 1} END {exit !found}'; then
            echo "$nb  [recompute${kernel:+, kernel $kernel}]"
        elif [ -n "$kernel" ]; then
            if installed "$kernel"; then
                echo "$nb  [kernel $kernel]"
            else
                echo "$nb  [kernel $kernel, not installed: skipped]"
            fi
        else
            echo "$nb"
        fi
    done
    exit 0
fi

missing=""
for kernel in $(echo "$recomputed" | awk '$2 != "innwop01" {print $2}' | sort -u); do
    installed "$kernel" || missing="$missing $kernel"
done
if [ -n "$missing" ]; then
    echo "recomputing needs the kernel of these environments, which is not installed:$missing" >&2
    echo "envs/README.md says how to create them; or leave those notebooks out of INNWOP_RECOMPUTE" >&2
    exit 2
fi

results=$(python -c 'import innwop; print(innwop.io.results_dir())')
mkdir -p "$results"
times="$results/run_times.csv"
if [ -z "$from" ] || [ ! -f "$times" ]; then
    echo "notebook,seconds" > "$times"
fi

total=$(echo $selected | wc -w | tr -d ' ')
if [ -n "$left_out" ]; then
    n=$(echo $left_out | wc -w | tr -d ' ')
    echo "left out: analyses/03_annotation, $n notebooks that build the annotated objects (--build-objects runs them)"
fi
i=0
begin=$SECONDS
for nb in $selected; do
    i=$((i + 1))
    start=$SECONDS
    kernel=$(kernel_of "$nb")
    if [ -n "$kernel" ] && ! installed "$kernel"; then
        printf '%3d/%d  %-72s skipped: needs the kernel %s (envs/README.md)\n' "$i" "$total" "$nb" "$kernel"
        continue
    fi
    run=(jupyter nbconvert --to notebook --execute --inplace --log-level=WARN --ExecutePreprocessor.timeout=-1)
    if [ -n "$kernel" ]; then
        # helper package of this checkout on the path
        run=(env PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}" "${run[@]}"
             --ExecutePreprocessor.kernel_name="$kernel")
    fi
    if ! "${run[@]}" "$nb"; then
        echo "failed: $nb" >&2
        exit 1
    fi
    seconds=$((SECONDS - start))
    echo "$nb,$seconds" >> "$times"
    printf '%3d/%d  %-72s %6d s\n' "$i" "$total" "$nb" "$seconds"
done
elapsed=$((SECONDS - begin))
echo "done in $((elapsed / 60)) min $((elapsed % 60)) s; run times in $times"
