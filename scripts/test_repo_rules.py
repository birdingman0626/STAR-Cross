"""Repository rules that used to be prose in CLAUDE.md, checked instead of described."""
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
        for path in re.findall(r"(?<![\w/.-])((?:scripts|source|docs|test)/[\w./-]+\.\w+)", text):
            self.assertIn(path, tracked, f"CLAUDE.md names a missing file: {path}")


if __name__ == "__main__":
    unittest.main()
