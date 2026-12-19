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
        for name in ("STAR_ENABLE_CUDA", "STAR_USE_AVX2", "STAR_LTO", "STAR_CAPTURE_SEEDS", "STAR_WARNINGS_AS_ERRORS"):
            defaults = re.findall(rf'option\({name}\s+"[^"]*"\s+(\w+)\)', CMAKE)
            self.assertTrue(defaults, f"{name} option not found")
            self.assertEqual(set(defaults), {"OFF"}, name)
        self.assertRegex(CMAKE, r'set\(STAR_PGO "OFF" CACHE STRING')


PROCESS_END = re.compile(r"(?<![\w.>])(?:std::)?(exit|_Exit|quick_exit|abort)\s*\(\s*([^)]*)\)")
FILE_FAILURE = re.compile(r"could not (open|create|make|write|close)|can ?not (open|create|write)|"
                          r"failed (to (open|create|write)|spawning)|readFilesCommand (failed|did not complete)", re.I)


def process_ends(code):
    """Line numbers where code ends the process other than with exit(0) or exit(EXIT_SUCCESS)."""
    code = strip_comments(code)
    return [code.count("\n", 0, m.start()) + 1 for m in PROCESS_END.finditer(code)
            if not (m.group(1) == "exit" and m.group(2).strip() in {"0", "EXIT_SUCCESS"})]


def parameter_exits_for_file_failures(code):
    """Line numbers of exitWithError(..., EXIT_CODE_PARAMETER) whose message reports a file-system failure."""
    lines, start = [], 0
    for call in re.finditer(r"exitWithError\s*\(", code):
        end = code.find(";", call.end())
        message = code[start:end]  # text since the previous fatal call: the message being built
        start = end
        if "EXIT_CODE_PARAMETER" in code[call.start():end] and FILE_FAILURE.search(message):
            lines.append(code.count("\n", 0, call.start()) + 1)
    return lines


class FatalErrors(unittest.TestCase):
    # Fatal errors end the process through exitWithError (ErrorWarning.cpp) and
    # FatalErrors.cpp, which pick exit or _Exit per thread. STAR_STITCH_VERIFY
    # mismatches abort on purpose: they are a diagnostic, not an error path.
    ALLOWED = {"ErrorWarning.cpp", "FatalErrors.cpp", "StitchCoreBridge.cpp"}

    def test_only_success_exits_outside_fatal_error_code(self):
        offenders, still_needed = [], set()
        for path in sorted(SOURCE.glob("*.[ch]*")):
            if path.suffix not in {".cpp", ".h", ".hpp", ".cu", ".cuh"}:
                continue
            lines = process_ends(path.read_text(encoding="utf-8", errors="replace"))
            if path.name in self.ALLOWED:
                still_needed |= {path.name} if lines else set()
            else:
                offenders += [f"{path.name}:{line}" for line in lines]
        self.assertEqual(offenders, [], "end the process with exitWithError(..., EXIT_CODE_*) instead")
        self.assertEqual(still_needed, self.ALLOWED, "ALLOWED lists a file that no longer ends the process: remove it")

    def test_rule_fires_on_real_exits_only(self):
        for code in ("exit(1);", "std::exit(EXIT_FAILURE);", "  abort();", "_Exit(code);", "std::quick_exit(2);"):
            self.assertEqual(process_ends(code), [1], code)
        for code in ("exit(0);", "std::exit(EXIT_SUCCESS);", "// exit(1);", "/* abort(); */", "obj.exit(1);",
                     "ptr->abort();", "exitWithError(msg, std::cerr, out, EXIT_CODE_PARAMETER, P);", "atexit(f);"):
            self.assertEqual(process_ends(code), [], code)


class FileErrorExitCodes(unittest.TestCase):
    # A file-system failure reported with EXIT_CODE_PARAMETER (102) tells users to fix
    # their parameters. Use EXIT_CODE_FILE_OPEN, EXIT_CODE_INPUT_FILES or EXIT_CODE_FILE_WRITE.
    def test_file_failures_do_not_exit_as_parameter_errors(self):
        offenders = [f"{path.name}:{line}" for path in sorted(SOURCE.glob("*.cpp"))
                     for line in parameter_exits_for_file_failures(path.read_text(encoding="utf-8", errors="replace"))]
        self.assertEqual(offenders, [])

    def test_rule_fires_on_file_failures_only(self):
        fatal = "exitWithError(errOut.str(), std::cerr, P.inOut->logMain, {}, P);"
        fires = ['errOut << "EXITING because of fatal INPUT FILE error: could not open readFilesIn=" << f;\n',
                 'errOut << "Failed spawning readFilesCommand\\n";\n',
                 'errOut << "EXITING: could not create output file " << name;\n']
        quiet = ['errOut << "EXITING because of fatal PARAMETER error: --outSAMopen must be Yes or No";\n',
                 'errOut << "the file name to open is empty: set --readFilesIn";\n',
                 'errOut << "--outFileNamePrefix cannot be empty";\n']
        for message in fires:
            self.assertEqual(parameter_exits_for_file_failures(message + fatal.format("EXIT_CODE_PARAMETER")), [2], message)
            self.assertEqual(parameter_exits_for_file_failures(message + fatal.format("EXIT_CODE_FILE_OPEN")), [], message)
        for message in quiet:
            self.assertEqual(parameter_exits_for_file_failures(message + fatal.format("EXIT_CODE_PARAMETER")), [], message)
        # The message is the text since the previous fatal call, so one file error does not taint the next exit.
        two = fires[0] + fatal.format("EXIT_CODE_FILE_OPEN") + "\n" + quiet[0] + fatal.format("EXIT_CODE_PARAMETER")
        self.assertEqual(parameter_exits_for_file_failures(two), [])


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
class TrackedFiles(unittest.TestCase):
    MAX_KB = 500
    # Vendored HTSlib test fixtures are large by design and never built into STAR.
    LARGE_OK_PREFIXES = ("source/htslib/test/",)

    def tracked(self):
        return sorted(set(git("ls-files", "-z").split("\0")) - {""})

    def test_no_large_files(self):
        # bin/ held 31 MB of upstream STAR 2.7.11b executables that were not STAR-Cross.
        # Binaries belong in releases; data belongs in data/ (gitignored).
        large = [f"{f}: {(ROOT / f).stat().st_size // 1024} KB" for f in self.tracked()
                 if (ROOT / f).is_file() and not f.startswith(self.LARGE_OK_PREFIXES)
                 and (ROOT / f).stat().st_size > self.MAX_KB * 1024]
        self.assertEqual(large, [], f"files over {self.MAX_KB} KB: attach binaries to a release, keep data out of git")

    def test_every_source_file_is_built(self):
        # Four upstream .cpp files sat in source/ for years outside the build, defining
        # functions nothing declared. A file CMake does not compile is dead or forgotten.
        cmake = CMAKE + (ROOT / "test/CMakeLists.txt").read_text(encoding="utf-8")
        unbuilt = [f for f in self.tracked() if re.fullmatch(r"source/[^/]+\.(cpp|c|cu)", f)
                   and not re.search(rf"(?<![\w/]){re.escape(f.split('/')[-1])}\b", cmake)]
        self.assertEqual(unbuilt, [], "add the file to STAR_SOURCES in source/CMakeLists.txt, or delete it")

    def test_release_notes_cover_every_release(self):
        # The 2026/12/05 release shipped without its RELEASEnotes.md entry.
        heading = re.compile(r"^(STAR-Cross --- \d{4}/\d{2}/\d{2} ::: .+)$", re.M)
        changes = heading.findall((ROOT / "CHANGES.md").read_text(encoding="utf-8"))
        notes = set(heading.findall((ROOT / "RELEASEnotes.md").read_text(encoding="utf-8")))
        self.assertEqual([h for h in changes if h not in notes], [], "add a RELEASEnotes.md entry with the same heading")

    def test_scripts_index_lists_every_tool(self):
        # Ten tools lost their only description when the dated docs were archived.
        index = (ROOT / "scripts/README.md").read_text(encoding="utf-8")
        listed = set(re.findall(r"^\| `([^`]+)` \|", index, re.M))
        tools = {f.split("/", 1)[1] for f in self.tracked() if f.startswith("scripts/") and "/" not in f.split("/", 1)[1]
                 and not f.split("/")[-1].startswith("test_") and f != "scripts/README.md"}
        self.assertEqual(sorted(tools - listed), [], "describe the new script in scripts/README.md")
        self.assertEqual(sorted(listed - tools), [], "scripts/README.md lists a script that no longer exists")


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
        for name in ("CLAUDE.md", "CONTRIBUTING.md", ".github/pull_request_template.md", "scripts/README.md"):
            text = (ROOT / name).read_text(encoding="utf-8")
            for path in re.findall(r"(?<![\w/.*-])((?:\.github|scripts|source|docs|test)/[\w./-]+\.\w+|\.[a-z][\w-]+(?:\.\w+)*)", text):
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
