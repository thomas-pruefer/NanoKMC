#pragma once

class SystemKMCActiveFilteredBase;

// Serve line-oriented requests on one initialized exact-clock system. Advance targets
// count original attempts. Reads and edits address fixed site IDs. The caller owns the system.
int RunNanoKMCSession(SystemKMCActiveFilteredBase& system);
