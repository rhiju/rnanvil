#pragma once
#include <cctype>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

namespace rnanvil {

struct Json {
    enum Type { Null, Bool, Number, String, Array, Object };
    Type type = Null;
    bool b = false;
    double num = 0.0;
    std::string str;
    std::vector<Json> arr;
    std::map<std::string, Json> obj;

    bool is_null() const { return type == Null; }
    bool is_bool() const { return type == Bool; }
    bool is_num() const { return type == Number; }
    bool is_str() const { return type == String; }
    bool is_arr() const { return type == Array; }
    bool is_obj() const { return type == Object; }

    bool has(const std::string& k) const { return is_obj() && obj.find(k) != obj.end(); }
    const Json& get(const std::string& k) const {
        static const Json nullv;
        if (!is_obj()) return nullv;
        auto it = obj.find(k);
        return it == obj.end() ? nullv : it->second;
    }
    std::string get_str(const std::string& k, const std::string& def = "") const {
        const auto& v = get(k);
        return v.is_str() ? v.str : def;
    }
    double get_num(const std::string& k, double def = 0.0) const {
        const auto& v = get(k);
        return v.is_num() ? v.num : def;
    }
    int get_int(const std::string& k, int def = 0) const {
        const auto& v = get(k);
        return v.is_num() ? static_cast<int>(std::llround(v.num)) : def;
    }
};

class JsonParser {
    const std::string& s;
    size_t i = 0;

    void ws() {
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    }
    char peek() const { return i < s.size() ? s[i] : '\0'; }
    char take() { return i < s.size() ? s[i++] : '\0'; }

    static void append_utf8(std::string& out, uint32_t cp) {
        if (cp <= 0x7F) out.push_back(static_cast<char>(cp));
        else if (cp <= 0x7FF) {
            out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else if (cp <= 0xFFFF) {
            out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else {
            out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        }
    }

    uint32_t hex4() {
        uint32_t v = 0;
        for (int k = 0; k < 4; ++k) {
            char c = take();
            v <<= 4;
            if (c >= '0' && c <= '9') v |= (c - '0');
            else if (c >= 'a' && c <= 'f') v |= (c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= (c - 'A' + 10);
            else throw std::runtime_error("Invalid unicode escape in JSON");
        }
        return v;
    }

    std::string parse_string() {
        if (take() != '"') throw std::runtime_error("Expected '\"'");
        std::string out;
        while (i < s.size()) {
            char c = take();
            if (c == '"') return out;
            if (c == '\\') {
                char e = take();
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': append_utf8(out, hex4()); break;
                    default: out.push_back(e); break;
                }
            } else {
                out.push_back(c);
            }
        }
        throw std::runtime_error("Unterminated JSON string");
    }

    Json parse_number() {
        size_t start = i;
        if (peek() == '-') ++i;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
        if (peek() == '.') {
            ++i;
            while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
        }
        if (peek() == 'e' || peek() == 'E') {
            ++i;
            if (peek() == '+' || peek() == '-') ++i;
            while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
        }
        Json v;
        v.type = Json::Number;
        v.num = std::stod(s.substr(start, i - start));
        return v;
    }

public:
    explicit JsonParser(const std::string& input) : s(input) {}

    Json parse() {
        ws();
        char c = peek();
        if (c == '{') {
            take();
            Json v;
            v.type = Json::Object;
            ws();
            if (peek() == '}') { take(); return v; }
            while (true) {
                ws();
                std::string k = parse_string();
                ws();
                if (take() != ':') throw std::runtime_error("Expected ':' in JSON object");
                v.obj[k] = parse();
                ws();
                char sep = take();
                if (sep == '}') return v;
                if (sep != ',') throw std::runtime_error("Expected ',' or '}' in JSON object");
            }
        }
        if (c == '[') {
            take();
            Json v;
            v.type = Json::Array;
            ws();
            if (peek() == ']') { take(); return v; }
            while (true) {
                v.arr.push_back(parse());
                ws();
                char sep = take();
                if (sep == ']') return v;
                if (sep != ',') throw std::runtime_error("Expected ',' or ']' in JSON array");
            }
        }
        if (c == '"') {
            Json v;
            v.type = Json::String;
            v.str = parse_string();
            return v;
        }
        if (c == 't' && s.compare(i, 4, "true") == 0) {
            i += 4;
            Json v; v.type = Json::Bool; v.b = true; return v;
        }
        if (c == 'f' && s.compare(i, 5, "false") == 0) {
            i += 5;
            Json v; v.type = Json::Bool; v.b = false; return v;
        }
        if (c == 'n' && s.compare(i, 4, "null") == 0) {
            i += 4;
            return Json{};
        }
        if (c == '-' || std::isdigit(static_cast<unsigned char>(c))) {
            return parse_number();
        }
        throw std::runtime_error(std::string("Unexpected JSON char: ") + c);
    }
};

inline Json parse_json(const std::string& s) {
    JsonParser p(s);
    return p.parse();
}

inline std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

inline std::string jstr(const std::string& s) { return "\"" + json_escape(s) + "\""; }

}  // namespace rnanvil
