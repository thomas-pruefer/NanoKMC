#include "NanoKMCSession.h"
#include "SystemKMCActiveFilteredBase.h"

#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {

// Requests and replies each occupy one line. Validate a complete request before
// invoking a mutating method so malformed input cannot advance or partly edit it.
class Request {
    std::string_view tail;

public:
    explicit Request(std::string_view line) : tail(line) {}

    std::string_view next() {
        const auto first = tail.find_first_not_of(" \t\r");
        if (first == tail.npos) {
            tail = {};
            return {};
        }
        tail.remove_prefix(first);
        const auto end = tail.find_first_of(" \t\r");
        const auto token = tail.substr(0, end);
        tail.remove_prefix(token.size());
        return token;
    }

    template<class UInt>
    UInt number() {
        const auto token = next();
        if (token.empty()) throw std::invalid_argument("missing integer");
        UInt value{};
        const auto end = token.data() + token.size();
        const auto parsed = std::from_chars(token.data(), end, value);
        if (parsed.ec != std::errc{} || parsed.ptr != end)
            throw std::invalid_argument("invalid integer");
        return value;
    }

    std::size_t count() {
        const auto n = number<std::size_t>();
        if (n > tail.size()) throw std::invalid_argument("missing batch entries");
        return n;
    }

    void finish() {
        if (!next().empty()) throw std::invalid_argument("unexpected trailing field");
    }

    std::vector<std::uint32_t> sites() {
        std::vector<std::uint32_t> result(count());
        for (auto& site : result) site = number<std::uint32_t>();
        finish();
        return result;
    }
};

std::string HexName(const std::string& name) {
    static constexpr char hex[] = "0123456789abcdef";
    std::string encoded = "x";
    for (unsigned char c : name) {
        encoded.push_back(hex[c >> 4]);
        encoded.push_back(hex[c & 15]);
    }
    return encoded;
}

bool Execute(SystemKMCActiveFilteredBase& system, Request& request) {
    const auto command = request.next();
    if (command == "advance") {
        const auto target = request.number<std::uint64_t>();
        request.finish();
        system.SessionAdvanceTo(target);
        system.FlushAcceptedEvents();
    } else if (command == "apply") {
        std::vector<std::pair<std::uint32_t, int>> changes(request.count());
        for (auto& change : changes) {
            change.first = request.number<std::uint32_t>();
            change.second = request.number<int>();
        }
        request.finish();
        system.SessionApply(changes);
    } else if (command == "read") {
        const auto labels = system.SessionRead(request.sites());
        std::cout << "NKMC1 OK";
        for (const auto label : labels) std::cout << ' ' << label;
        std::cout << std::endl;
        return true;
    } else if (command == "coordinates") {
        const auto coordinates = system.SessionCoordinates(request.sites());
        std::cout << "NKMC1 OK";
        for (const auto& position : coordinates)
            std::cout << ' ' << position[0] << ' ' << position[1] << ' ' << position[2];
        std::cout << std::endl;
        return true;
    } else if (command == "names") {
        request.finish();
        const auto names = system.SessionSpeciesNames();
        std::cout << "NKMC1 OK";
        for (const auto& name : names) std::cout << ' ' << HexName(name);
        std::cout << std::endl;
        return true;
    } else if (command == "inventory") {
        request.finish();
        std::cout << "NKMC1 OK";
        for (const long count : system.SessionInventory()) std::cout << ' ' << count;
        std::cout << std::endl;
        return true;
    } else if (command == "stats") {
        request.finish();
        std::cout << "NKMC1 OK " << system.SessionAttempt() << ' ' << system.SessionEligible()
                  << ' ' << system.SessionAccepted() << ' ' << system.SessionSelected()
                  << ' ' << system.SessionSites() << std::endl;
        return true;
    } else if (command == "validate") {
        request.finish();
        system.SessionValidate();
    } else if (command == "close") {
        request.finish();
        system.CloseAcceptedEvents();
        std::cout << "NKMC1 OK" << std::endl;
        return false;
    } else {
        throw std::invalid_argument("unknown session command");
    }
    std::cout << "NKMC1 OK" << std::endl;
    return true;
}
}  // namespace

int RunNanoKMCSession(SystemKMCActiveFilteredBase& system) {
    if (system.SessionTracksParticles()) {
        std::cerr << "An occupation-editing session requires ParticleTracking=off. "
                     "Particle identities across insertion or replacement are undefined.\n";
        return 2;
    }
    std::cin.tie(nullptr);
    std::cout << "NKMC1 READY" << std::endl;
    std::string line;
    while (std::getline(std::cin, line)) {
        try {
            Request request(line);
            if (!Execute(system, request)) return 0;
        } catch (const std::invalid_argument& e) {
            std::cout << "NKMC1 ERROR " << e.what() << std::endl;
        } catch (const std::out_of_range& e) {
            std::cout << "NKMC1 ERROR " << e.what() << std::endl;
        } catch (const std::exception& e) {
            std::cerr << "Session failed: " << e.what() << '\n';
            return 2;
        }
    }
    system.CloseAcceptedEvents();
    return std::cin.eof() ? 0 : 2;
}
