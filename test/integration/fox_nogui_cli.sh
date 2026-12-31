#!/usr/bin/env bash
set -eu

ROOT_DIR="$1"
FOX_NOGUI="$ROOT_DIR/Fox/src/Fox-nogui"
TMP_DIR="$ROOT_DIR/test/integration/.tmp"

# shellcheck source=/dev/null
. "$ROOT_DIR/test/scripts/test_runner.sh"

rm -rf "$TMP_DIR"
mkdir -p "$TMP_DIR"

if [ ! -x "$FOX_NOGUI" ]; then
  echo "Missing executable: $FOX_NOGUI"
  echo "Build it first with: make -f gnu.mak -C $ROOT_DIR/Fox Fox-nogui"
  exit 1
fi

TEST_TIMEOUT="${FOX_TEST_TIMEOUT:-30s}"

run_test "integration::cimetidine-cli" \
  bash -c '"$1" "$2/Fox/example/Cimetidine-powder.xml" --nogui --silent -n 100 -o "$3/cimetidine-out.xml" && [ -s "$3/cimetidine-out.xml" ] && grep -q "Cimetidine" "$3/cimetidine-out.xml"' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

# Tutorial-equivalent cimetidine workflow:
# crystal + xray powder pattern + MonteCarlo already encoded in example XML.
run_test "integration::tutorial-cimetidine" \
  bash -c '"$1" "$2/Fox/example/Cimetidine-powder.xml" --nogui --silent --randomize -n 1000 --nbrun 1 -o "$3/tutorial-cimetidine-out.xml" && [ -s "$3/tutorial-cimetidine-out.xml" ] && grep -q "Cimetidine" "$3/tutorial-cimetidine-out.xml"' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

# Tutorial-equivalent PbSO4 workflow with two powder patterns (xray + neutron)
# and one MonteCarlo optimization object.
run_test "integration::tutorial-pbso4-joint" \
  bash -c '"$1" "$2/Fox/example/pbso4-joint.xml" --nogui --silent --randomize -n 1000 --nbrun 1 -o "$3/tutorial-pbso4-out.xml" && [ -s "$3/tutorial-pbso4-out.xml" ] && grep -q "PbSO4" "$3/tutorial-pbso4-out.xml"' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

# Tutorial-equivalent YLID single-crystal workflow:
# crystal + molecule + DiffractionDataSingleCrystal + MonteCarlo from example XML.
run_test "integration::tutorial-ylid-singlecrystal" \
  bash -c 'gzip -cd "$2/Fox/example/ylid.xml.gz" | sed "s/<Option Name=\"Automatic Least Squares Refinement\" Choice=\"1\" ChoiceName=\"At the end of each run\"\\/>/<Option Name=\"Automatic Least Squares Refinement\" Choice=\"0\" ChoiceName=\"Never\"\\/>/" > "$3/ylid-work.xml" && "$1" "$3/ylid-work.xml" --nogui --silent --randomize -n 1000 --nbrun 1 -o "$3/tutorial-ylid-out.xml" && [ -s "$3/tutorial-ylid-out.xml" ] && grep -q "DiffractionDataSingleCrystal" "$3/tutorial-ylid-out.xml"' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

# Saving a project, loading it and saving it again must give the same file, except for the date.
run_test "integration::fox-xml-round-trip" \
  bash -c 'cd "$3" && for f in Cimetidine-powder pbso4-joint; do "$1" "$2/Fox/example/$f.xml" --nogui -n 0 -o a.xml && "$1" a.xml --nogui -n 0 -o b.xml && [ "$(grep -c "^ *<Crystal " b.xml)" = 1 ] && a=$(tail -n +2 a.xml) && [ -n "$a" ] && [ "$a" = "$(tail -n +2 b.xml)" ] || { echo "$f: different after a round trip"; exit 1; }; done' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

run_test "integration::fox-cif-to-xml" \
  bash -c 'cd "$3" && "$1" "$2/test/data/cif/PbSO4-COD-1528837.cif" "$2/test/data/cif/quartz-COD-9000775.cif" --nogui --silent -n 0 -o cif.xml && [ "$(grep -c "^ *<Crystal " cif.xml)" = 2 ]' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

run_test "integration::fox-cif2pattern" \
  bash -c 'cd "$3" && cp "$2/test/data/cif/quartz-COD-9000775.cif" quartz.cif && "$1" --nogui --cif2pattern 1.5406 90 500 .1 quartz.cif && [ "$(grep -vc "^ *#" quartz.cif_0.dat)" -ge 500 ]' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"

# A file which cannot be loaded must stop Fox with an error (and not a crash), before anything is saved.
run_test "integration::fox-failed-load" \
  bash -c 'cd "$3" && head -c 3000 "$2/Fox/example/Cimetidine-powder.xml" > truncated.xml && echo "data_empty" > empty.cif && for f in truncated.xml empty.cif missing.xml missing.cif; do rc=0; "$1" "$2/Fox/example/Cimetidine-powder.xml" "$f" --nogui -n 0 -o failed.xml > failed.log 2>&1 || rc=$?; [ "$rc" = 1 ] && grep -q "Failed loading: $f" failed.log && [ ! -e failed.xml ] || { cat failed.log; echo "$f: exit code $rc"; exit 1; }; done' \
  -- "$FOX_NOGUI" "$ROOT_DIR" "$TMP_DIR"
