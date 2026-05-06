#pragma once

#include <stdexcept>

enum class security_model {
	semi_honest = 0,
	malicious = 1
};

inline const char* to_string(security_model model) {
	switch (model) {
	case security_model::semi_honest:
		return "semi_honest";
	case security_model::malicious:
		return "malicious";
	}
	throw std::invalid_argument("unknown security model");
}

inline security_model combine_security_model(security_model lhs, security_model rhs) {
	if (lhs == security_model::malicious || rhs == security_model::malicious) {
		return security_model::malicious;
	}
	return security_model::semi_honest;
}
