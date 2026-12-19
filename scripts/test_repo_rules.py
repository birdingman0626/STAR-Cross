"""Repository rules that used to be prose in CLAUDE.md, checked instead of described."""
import os
import re
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "source"
CMAKE = (SOURCE / "CMakeLists.txt").read_text(encoding="utf-8")


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True, check=True).stdout


def in_git_checkout():
    try:
        return git("rev-parse", "--is-inside-work-tree").strip() == "true"
    except (OSError, subprocess.CalledProcessError):
        return False


def strip_comments(code):
    code = re.sub(r"/\*.*?\*/", "", code, flags=re.S)
    return re.sub(r"//[^\n]*", "", code)


class BuildDefaults(unittest.TestCase):
    def test_host_language_is_cxx20_only(self):
        self.assertRegex(CMAKE, r"set\(CMAKE_CXX_STANDARD 20\)")
        self.assertRegex(CMAKE, r"set\(CMAKE_CXX_STANDARD_REQUIRED ON\)")

    def test_optional_acceleration_is_off_by_default(self):
        # CUDA, AVX2, LTO and seed capture are opt-in; PGO defaults to OFF.
        for name in ("STAR_ENABLE_CUDA", "STAR_USE_AVX2", "STAR_LTO", "STAR_CAPTURE_SEEDS"):
            defaults = re.findall(rf'option\({name}\s+"[^"]*"\s+(\w+)\)', CMAKE)
            self.assertTrue(defaults, f"{name} option not found")
            self.assertEqual(set(defaults), {"OFF"}, name)
        self.assertRegex(CMAKE, r'set\(STAR_PGO "OFF" CACHE STRING')


class FatalErrors(unittest.TestCase):
    # Fatal errors end the process through exitWithError (ErrorWarning.cpp) and
    # FatalErrors.cpp, which pick exit or _Exit per thread. STAR_STITCH_VERIFY
    # mismatches abort on purpose: they are a diagnostic, not an error path.
    ALLOWED = {"ErrorWarning.cpp", "FatalErrors.cpp", "StitchCoreBridge.cpp"}
    PROCESS_END = re.compile(r"(?<![\w.>])(?:std::)?(exit|_Exit|quick_exit|abort)\s*\(\s*([^)]*)\)")

    def test_only_success_exits_outside_fatal_error_code(self):
        offenders = []
        for path in sorted(SOURCE.glob("*.[ch]*")):
            if path.name in self.ALLOWED or path.suffix not in {".cpp", ".h", ".hpp", ".cu", ".cuh"}:
                continue
            code = strip_comments(path.read_text(encoding="utf-8", errors="replace"))
            for match in self.PROCESS_END.finditer(code):
                if match.group(1) == "exit" and match.group(2).strip() in {"0", "EXIT_SUCCESS"}:
                    continue
                line = code.count("\n", 0, match.start()) + 1
                offenders.append(f"{path.name}:{line}: {match.group(0)}")
        self.assertEqual(offenders, [], "end the process with exitWithError(..., EXIT_CODE_*) instead")


class FileErrorExitCodes(unittest.TestCase):
    # A file-system failure reported with EXIT_CODE_PARAMETER (102) tells users to fix
    # their parameters. Use EXIT_CODE_FILE_OPEN, EXIT_CODE_INPUT_FILES or EXIT_CODE_FILE_WRITE.
    FILE_FAILURE = re.compile(r"could not (open|create|make|write|close)|can ?not (open|create|write)|"
                              r"failed (to (open|create|write)|spawning)|readFilesCommand (failed|did not complete)", re.I)

    def test_file_failures_do_not_exit_as_parameter_errors(self):
        offenders = []
        for path in sorted(SOURCE.glob("*.cpp")):
            code = path.read_text(encoding="utf-8", errors="replace")
            start = 0
            for call in re.finditer(r"exitWithError\s*\(", code):
                end = code.find(";", call.end())
                message = code[start:end]  # text since the previous fatal call: the message being built
                start = end
                if "EXIT_CODE_PARAMETER" in code[call.start():end] and self.FILE_FAILURE.search(message):
                    offenders.append(f"{path.name}:{code.count(chr(10), 0, call.start()) + 1}")
        self.assertEqual(offenders, [])


class SourceBoundaries(unittest.TestCase):
    # F-03: the bundled Simple Good-Turing code serves EmptyDrops only.
    SGT_USERS = {"SoloFeature_emptyDrops_CR.cpp"}
    # F-05: headers that exist only after configure. Everything else must be tracked, or a
    # clean checkout fails to build while the author's tree still works.
    GENERATED_HEADERS = {
        "httplib.h": "fetched by CMake for the web UI",
        "parametersDefault.xxd": "generated from source/parametersDefault at build time",
    }
    INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*"([^"]+)"', re.M)

    def own_sources(self):
        for path in sorted(SOURCE.rglob("*")):
            relative = path.relative_to(SOURCE).as_posix()
            if path.suffix in {".cpp", ".h", ".hpp", ".c", ".cu", ".cuh"} and path.is_file() \
                    and not relative.startswith(("htslib/", "SimpleGoodTuring/", "build")):
                yield path, re.sub(r"/\*.*?\*/", "", path.read_text(encoding="utf-8", errors="replace"), flags=re.S)

    def test_simple_good_turing_stays_inside_emptydrops(self):
        users = {path.name for path, code in self.own_sources()
                 if any("sgt.h" in include or "SimpleGoodTuring" in include for include in self.INCLUDE.findall(code))}
        self.assertEqual(users, self.SGT_USERS, "include SimpleGoodTuring/sgt.h only from SoloFeature_emptyDrops_CR.cpp")

    @unittest.skipUnless(in_git_checkout(), "needs a git checkout")
    def test_quoted_includes_are_tracked(self):
        tracked = set(git("ls-files", "-z").split("\0"))
        missing, used = [], set()
        for path, code in self.own_sources():
            if path.relative_to(ROOT).as_posix() not in tracked:
                continue
            for match in self.INCLUDE.finditer(code):
                include = match.group(1)
                if include in self.GENERATED_HEADERS:
                    used.add(include)
                    continue
                candidates = (path.parent / include, SOURCE / include)
                if not any(os.path.normpath(c.relative_to(ROOT)).replace("\\", "/") in tracked
                           for c in candidates if ROOT in c.resolve().parents):
                    missing.append(f"{path.relative_to(ROOT).as_posix()}:{code.count(chr(10), 0, match.start()) + 1}: {include}")
        self.assertEqual(missing, [], "git add the header, or list it in GENERATED_HEADERS with the reason")
        self.assertEqual(used, set(self.GENERATED_HEADERS), "GENERATED_HEADERS has entries nothing includes")


class TestScripts(unittest.TestCase):
    # F-04: a test nothing runs protects nothing. Each scripts/test_*.py is found by unittest
    # discovery, or named by ctest, a workflow or another script. List exceptions with the reason.
    RUN_BY_HAND = {
        "test_gpu_sjdb_integration.py": "needs a CUDA device; no CI runner has one",
    }

    def test_every_test_script_is_run_by_something(self):
        runners = [ROOT / "test/CMakeLists.txt", SOURCE / "CMakeLists.txt",
                   *sorted((ROOT / ".github/workflows").glob("*.yml")), *sorted((ROOT / "extras/tests/scripts").glob("*")),
                   *sorted((ROOT / "scripts").glob("*.sh"))]
        scripts = sorted((ROOT / "scripts").glob("*.py"))
        text = {p: p.read_text(encoding="utf-8", errors="replace") for p in [*runners, *scripts] if p.is_file()}
        orphans = []
        for script in (p for p in scripts if p.name.startswith("test_")):
            discovered = "unittest.TestCase" in text[script]
            named = any(re.search(rf"\b{re.escape(script.stem)}\b", body) for p, body in text.items() if p not in (script, Path(__file__).resolve()))
            if not discovered and not named:
                orphans.append(script.name)
        self.assertEqual(sorted(orphans), sorted(self.RUN_BY_HAND), "register the test in test/CMakeLists.txt, or list it in RUN_BY_HAND")


@unittest.skipUnless(in_git_checkout(), "needs a git checkout")
class TrackedText(unittest.TestCase):
    LINK = re.compile(r"\]\(([^)#\s]+)(?:#[^)]*)?\)")

    def tracked(self):
        return set(git("ls-files", "-z").split("\0")) - {""}

    def test_no_tracked_file_is_gitignored(self):
        # Vendored HTSlib keeps upstream's .gitignore, which names generated headers we ship.
        ignored = [f for f in git("ls-files", "-ci", "--exclude-standard").split() if not f.startswith("source/htslib/")]
        self.assertEqual(ignored, [], "tracked but gitignored: untrack them or fix .gitignore")

    def test_markdown_links_point_at_tracked_files(self):
        tracked = self.tracked()
        broken = []
        for doc in sorted(f for f in tracked if f.endswith(".md") and not f.startswith("source/htslib/")):
            text = (ROOT / doc).read_text(encoding="utf-8", errors="replace")
            text = re.sub(r"```.*?```", "", text, flags=re.S)
            for target in self.LINK.findall(text):
                if re.match(r"^[a-z]+:", target) or target.startswith("/"):
                    continue
                resolved = (ROOT / doc).parent.joinpath(target).resolve()
                try:
                    relative = resolved.relative_to(ROOT).as_posix()
                except ValueError:
                    continue  # GitHub web path such as ../../security/advisories/new

                if relative not in tracked and not any(f.startswith(relative + "/") for f in tracked):
                    broken.append(f"{doc}: {target}")
        self.assertEqual(broken, [])

    def test_agent_instructions_stay_small_and_current(self):
        text = (ROOT / "CLAUDE.md").read_text(encoding="utf-8")
        self.assertLessEqual(len(text.encode()), 1024, "CLAUDE.md holds only what checks cannot catch; see docs/README.md")
        tracked = self.tracked()
        for name in ("CLAUDE.md", "CONTRIBUTING.md"):
            text = (ROOT / name).read_text(encoding="utf-8")
            for path in re.findall(r"(?<![\w/.-])((?:\.github|scripts|source|docs|test)/[\w./-]+\.\w+|\.[a-z][\w-]+(?:\.\w+)*)", text):
                self.assertTrue(path in tracked, f"{name} names a missing file: {path}")

    def test_links_to_this_project_use_its_repository(self):
        # F-02: CONTRIBUTING.md sent issues to birdingman0626/STAR, which is not this repository.
        wrong = []
        for doc in sorted(f for f in self.tracked() if f.endswith((".md", ".yml", ".py")) and not f.startswith("source/htslib/")):
            text = (ROOT / doc).read_text(encoding="utf-8", errors="replace")
            wrong += [f"{doc}: {m}" for m in re.findall(r"github\.com/birdingman0626/[\w.-]+", text)
                      if m.rsplit("/", 1)[1] not in {"STAR-Cross", "STAR-Cross.git"} and doc != "scripts/test_repo_rules.py"]
        self.assertEqual(wrong, [])


if __name__ == "__main__":
    unittest.main()
