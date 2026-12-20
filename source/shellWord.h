#ifndef CODE_shellWord
#define CODE_shellWord

#include <string>
#ifdef _WIN32
#include <cstdlib>
#endif

// One word of a shell command line that the shell must take literally, such as a read file name
// given to --readFilesCommand. POSIX sh: single quotes, each ' written as '\''. cmd.exe expands
// %VAR% even inside double quotes, so on Windows the value is put in the environment variable
// envName and the word is "%envName%": cmd expands it once and does not expand the result again.
// Windows file names cannot hold the " that would end the quotes.
inline std::string shellWord(const std::string &value, [[maybe_unused]] const char *envName) {
#ifdef _WIN32
    _putenv_s(envName, value.c_str());
    return std::string("\"%") + envName + "%\"";
#else
    std::string word = "'";
    for (const char c : value) {
        if (c == '\'') word += "'\\''";
        else word += c;
    }
    return word + "'";
#endif
}

#endif
