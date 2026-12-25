// M0.10-T03: GapAnalysis report generation (Markdown + JSON)
//
// Spécification CFDX v0.7 issue #425 §Gap Analysis Engine
// ---------------------------------------------------------------------------
// Generates human-readable Markdown and machine-readable JSON reports
// from the accumulated findings of a conversion.
#include "io_interface.h"

#include <sstream>
#include <iomanip>

namespace cfdx {
namespace io {

// ---------------------------------------------------------------------------
// JSON serialisation (manual, no external dependency)
// ---------------------------------------------------------------------------
static std::string json_escape(const std::string& s) {
    static const char* hex = "0123456789abcdef";
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b";  break;
            case '\f': out += "\\f";  break;
            case '\n': out += "\\n";  break;
            case '\r': out += "\\r";  break;
            case '\t': out += "\\t";  break;
            default:
                if (c < 0x20) {
                    // Raw control characters are invalid in JSON strings.
                    out += "\\u00";
                    out += hex[c >> 4];
                    out += hex[c & 0x0f];
                } else {
                    out += static_cast<char>(c);
                }
                break;
        }
    }
    return out;
}

// Escape a value for a Markdown table cell: a raw '|' or newline would
// split the row into extra columns/lines. Mirrors the Python report.
static std::string markdown_cell(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (std::size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        switch (c) {
            case '\\': out += "\\\\"; break;
            case '|':  out += "\\|";  break;
            case '\r':
                out += "<br>";
                if (i + 1 < s.size() && s[i + 1] == '\n') ++i;
                break;
            case '\n': out += "<br>"; break;
            default:   out += c;      break;
        }
    }
    return out;
}

std::string GapAnalysis::to_json() const {
    std::ostringstream ss;
    ss << std::boolalpha;
    ss << "{\n";
    ss << "  \"has_blocking\": " << has_blocking() << ",\n";
    ss << "  \"summary\": {\n";
    ss << "    \"supported\": " << n_supported() << ",\n";
    ss << "    \"approximated\": " << n_approximated() << ",\n";
    ss << "    \"unsupported_nonblocking\": " << n_unsupported_nonblocking() << ",\n";
    ss << "    \"unsupported_blocking\": " << n_unsupported_blocking() << ",\n";
    ss << "    \"unavailable\": " << n_unavailable() << ",\n";
    ss << "    \"total\": " << findings_.size() << "\n";
    ss << "  },\n";
    ss << "  \"findings\": [\n";
    for (std::size_t i = 0; i < findings_.size(); ++i) {
        const auto& f = findings_[i];
        ss << "    {\n";
        ss << "      \"severity\": \"" << to_string(f.severity) << "\",\n";
        ss << "      \"category\": \"" << json_escape(f.category) << "\",\n";
        ss << "      \"feature\": \"" << json_escape(f.feature) << "\",\n";
        ss << "      \"detail\": \"" << json_escape(f.detail) << "\",\n";
        ss << "      \"suggestion\": \"" << json_escape(f.suggestion) << "\"\n";
        ss << "    }";
        if (i + 1 < findings_.size()) ss << ",";
        ss << "\n";
    }
    ss << "  ]\n";
    ss << "}\n";
    return ss.str();
}

// ---------------------------------------------------------------------------
// Markdown serialisation
// ---------------------------------------------------------------------------
std::string GapAnalysis::to_markdown() const {
    std::ostringstream ss;

    ss << "# Gap Analysis Report\n\n";
    ss << "## Summary\n\n";
    ss << "| Severity | Count |\n";
    ss << "|----------|-------|\n";
    ss << "| Supported / Mapped | " << n_supported() << " |\n";
    ss << "| Approximated | " << n_approximated() << " |\n";
    ss << "| Unsupported (non-blocking) | " << n_unsupported_nonblocking() << " |\n";
    ss << "| Unsupported (blocking) | " << n_unsupported_blocking() << " |\n";
    ss << "| Unavailable (source info missing) | " << n_unavailable() << " |\n";
    ss << "| **Total** | " << findings_.size() << " |\n";
    ss << "\n";
    ss << "**Blocking incompatibilities:** "
       << (has_blocking() ? "YES — conversion blocked" : "NONE") << "\n\n";

    // Group by severity for readability
    static const struct { Severity sev; const char* header; } categories[] = {
        {Severity::SUPPORTED,             "## 1. Supported / Mapped Features\n"},
        {Severity::APPROXIMATED,          "## 2. Approximated / Fallback Mappings\n"},
        {Severity::UNAVAILABLE,           "## 3. Unavailable Source Information\n"},
        {Severity::UNSUPPORTED_NONBLOCK,  "## 4. Unsupported Features (non-blocking)\n"},
        {Severity::UNSUPPORTED_BLOCK,     "## 5. Unsupported Features (blocking)\n"},
    };

    for (const auto& cat : categories) {
        bool any = false;
        for (const auto& f : findings_) {
            if (f.severity == cat.sev) {
                if (!any) {
                    ss << cat.header;
                    ss << "\n| Category | Feature | Detail | Suggestion |\n";
                    ss << "|----------|---------|--------|------------|\n";
                    any = true;
                }
                ss << "| " << markdown_cell(f.category) << " | " << markdown_cell(f.feature)
                   << " | " << markdown_cell(f.detail) << " | "
                   << (f.suggestion.empty() ? "—" : markdown_cell(f.suggestion)) << " |\n";
            }
        }
        if (!any) {
            ss << cat.header;
            ss << "\n_None._\n";
        }
        ss << "\n";
    }

    return ss.str();
}

}  // namespace io
}  // namespace cfdx
