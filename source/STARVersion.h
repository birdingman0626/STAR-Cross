#ifndef STAR_VERSION_H
#define STAR_VERSION_H

// Defined in the build-generated STARVersionInfo.cpp, which is refreshed on
// every build, so the reported commit follows the checked-out revision.
extern const char* const starVersionString;
extern const char* const starGitCommit;

#define STAR_VERSION starVersionString
#define GIT_BRANCH_COMMIT_DIFF starGitCommit

#endif
