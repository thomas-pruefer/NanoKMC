#pragma once

#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <process.h>
#include <windows.h>
#else
#include <unistd.h>
#endif

// Launch the case reader once, outside the simulation. Pass arguments directly
// to Python so manifest and result paths never become shell expressions.
inline int RunCaseCli(int argc, char** argv) {
    namespace fs = std::filesystem;
    for (int i = 2; i < argc; ++i) {
        const std::string arg(argv[i]);
        if (arg == "--") break;
        if (arg == "--exe" || arg.rfind("--exe=", 0) == 0 ||
            arg == "--case-protocol" || arg.rfind("--case-protocol=", 0) == 0) {
            std::cerr << "The case launcher selects its own worker and adapter protocol. "
                         "Invoke the desired executable directly.\n";
            return 2;
        }
    }
    std::error_code ec;
#ifdef _WIN32
    std::wstring module(32768, L'\0');
    auto length = GetModuleFileNameW(nullptr, module.data(), static_cast<DWORD>(module.size()));
    if (!length || length == module.size()) return 2;
    module.resize(length);
    const fs::path exe(module);
#else
    auto exe = fs::canonical("/proc/self/exe", ec);
    if (ec) exe = fs::absolute(argv[0]);
#endif
    const auto script = exe.parent_path() / "nanokmc_io" / "nanokmc_case_run.py";
    if (!fs::is_regular_file(script)) {
        std::cerr << "Missing NanoKMC case reader: " << script << '\n';
        return 2;
    }
#ifdef _WIN32
    // Windows spawn joins argv with spaces. Quote path arguments including a
    // possible trailing backslash before the closing quotation mark.
    auto quote = [](const std::wstring& value) {
        std::wstring result = L"\"";
        size_t slashes = 0;
        for (wchar_t c : value) {
            if (c == L'\\') { ++slashes; continue; }
            result.append(c == L'"' ? 2 * slashes + 1 : slashes, L'\\');
            result += c;
            slashes = 0;
        }
        return result.append(2 * slashes, L'\\') + L'"';
    };
    std::vector<std::wstring> args{L"python", L"-B", quote(script.wstring()), L"--case-protocol=1",
                                  L"--exe", quote(exe.wstring())};
    for (int i = 2; i < argc; ++i) args.push_back(quote(fs::path(argv[i]).wstring()));
    std::vector<const wchar_t*> raw;
    for (const auto& arg : args) raw.push_back(arg.c_str());
    raw.push_back(nullptr);
    const auto status = _wspawnvp(_P_WAIT, L"python", raw.data());
    if (status >= 0) return static_cast<int>(status);
#else
    std::vector<std::string> args{"python3", "-B", script.string(), "--case-protocol=1", "--exe", exe.string()};
    for (int i = 2; i < argc; ++i) args.emplace_back(argv[i]);
    std::vector<char*> raw;
    for (auto& arg : args) raw.push_back(arg.data());
    raw.push_back(nullptr);
    execvp(raw[0], raw.data());
#endif
    std::cerr << "The case command requires Python 3.10 or newer on PATH.\n";
    return 2;
}
