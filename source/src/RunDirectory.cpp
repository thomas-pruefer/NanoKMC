// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "RunDirectory.h"

#include <fstream>

#ifdef _WIN32
#include <windows.h>
#else
#include <cerrno>
#include <sys/wait.h>
#include <unistd.h>
#endif

std::string RunDirectory::InputParam(const std::string& paramname, const std::string& filename, bool* found) const {
    std::string line;
    const std::string key = paramname + "=";

    std::ifstream inputfile(RunPath(filename));
    while (std::getline(inputfile, line)) {
        const std::size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;
        if (line.compare(first, 2, "//") == 0) continue;
        if (line.compare(first, key.size(), key) != 0) continue;

        const std::size_t valueBegin = first + key.size();
        std::size_t semi = line.find(";", valueBegin);
        if (semi == std::string::npos) semi = line.size();
        std::string param = line.substr(valueBegin, semi - valueBegin);

        const std::size_t valueFirst = param.find_first_not_of(" \t\r\n");
        const std::size_t valueLast = param.find_last_not_of(" \t\r\n");
        if (valueFirst == std::string::npos) {
            param.clear();
        } else {
            param = param.substr(valueFirst, valueLast - valueFirst + 1);
        }

        if (param.size() >= 2 && param.front() == '"' && param.back() == '"') {
            param = param.substr(1, param.size() - 2);
        }
        if (found) *found = true;
        return param;
    }
    if (found) *found = false;
    return "-1";
}

bool RunDirectory::RunArchive(const std::string& command) const {
    // Archive members must retain their original relative names. Only the
    // helper runs in the instance directory; the parent and its peers never
    // change cwd. In particular, the directory is never shell command text.
#ifdef _WIN32
    wchar_t systemDirectory[MAX_PATH];
    const auto length = GetSystemDirectoryW(systemDirectory, MAX_PATH);
    if (!length || length >= MAX_PATH) return false;
    const auto shell = std::filesystem::path(systemDirectory) / L"cmd.exe";
    // Permit PATH-selected .cmd helpers as well as executables, without
    // implicitly searching the run directory for zip, unzip or python.
    // The installed helper resolves its active-case marker against its own
    // cwd. The constant dot authorizes exactly this child directory.
    auto line = std::wstring(L"cmd.exe /d /v:off /s /c \"set NANOKMC_CASE_NATIVE=.&set NoDefaultCurrentDirectoryInExePath=1&")
              + std::wstring(command.begin(), command.end()) + L"\"";
    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    PROCESS_INFORMATION process{};
    if (!CreateProcessW(shell.c_str(), line.data(), nullptr, nullptr, TRUE, 0,
                        nullptr, directory_.c_str(), &startup, &process))
        return false;
    CloseHandle(process.hThread);
    DWORD code;
    const bool success = WaitForSingleObject(process.hProcess, INFINITE) == WAIT_OBJECT_0
                         && GetExitCodeProcess(process.hProcess, &code) && code == 0;
    CloseHandle(process.hProcess);
    return success;
#else
    const auto invocation = "NANOKMC_CASE_NATIVE=. " + command;
    const auto child = fork();
    if (child < 0) return false;
    if (child == 0) {
        if (chdir(directory_.c_str()) == 0)
            execl("/bin/sh", "sh", "-c", invocation.c_str(), static_cast<char*>(nullptr));
        _exit(127);
    }
    int status;
    pid_t result;
    do {
        result = waitpid(child, &status, 0);
    } while (result < 0 && errno == EINTR);
    return result == child && WIFEXITED(status) && WEXITSTATUS(status) == 0;
#endif
}
