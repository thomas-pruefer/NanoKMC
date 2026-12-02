#pragma once

#include <string>

inline constexpr char NewmanBarkemaId[] = "KMCNewmanBarkema";
inline constexpr char GenericExchangeId[] = "KMCActiveFilteredGeneric";
inline constexpr char BinaryExchangeId[] = "KMCActiveFilteredBinaryNN";

inline bool IsNewmanBarkemaMethod(const std::string& id) {
    return id == NewmanBarkemaId || id == GenericExchangeId || id == BinaryExchangeId;
}
