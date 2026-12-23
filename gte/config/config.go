package config

import (
	"encoding/json"
	"os"
)

type Config struct {
	Parameters map[string]string // термодинамические параметры
}

func New() *Config {
	var err error

	data, err := os.ReadFile("parameters.json")
	if err != nil {
		panic(err)
	}

	var parameters = make(map[string]string, 42)
	if err = json.Unmarshal(data, &parameters); err != nil {
		panic(err)
	}

	return &Config{
		Parameters: parameters,
	}
}
