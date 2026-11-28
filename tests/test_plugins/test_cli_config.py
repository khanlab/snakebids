from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Literal

import more_itertools as itx
import pytest
from hypothesis import given
from hypothesis import strategies as st

from snakebids import bidsapp
from snakebids.exceptions import ConfigError
from snakebids.plugins.bidsargs import BidsArgs
from snakebids.plugins.cli_config import CliConfig


class TestMakesUnderscoreDashAliases:
    @given(
        args=st.lists(
            st.from_regex(r"[^-_\n]+-[^-_\n]+_[^-_\n]+", fullmatch=True),
            max_size=5,
            unique=True,
        )
    )
    @pytest.mark.parametrize("hot", [("dashed",), ("scored",)])
    def test_underscores_to_dashes(
        self, args: list[str], hot: Literal["dashed", "scored"]
    ):
        cli = CliConfig()
        parser = argparse.ArgumentParser()
        dashed = ["--" + s.replace("_", "-") for s in args]
        scored = ["--" + s.replace("-", "_") for s in args]
        curr = dashed if hot == "dashed" else scored
        opp = scored if hot == "dashed" else dashed
        config = {"parse_args": {arg: {"action": "store_true"} for arg in curr}}
        cli.add_cli_arguments(parser, config, {})
        nm = parser.parse_args(opp)
        assert all(nm.__dict__.values())
        assert len(nm.__dict__) == len(args)

    @given(arg=st.text().filter(lambda s: not s.startswith("-") and len(s)))
    def test_positional_args_added_without_conversion(self, arg: str):
        cli = CliConfig()
        parser = argparse.ArgumentParser()
        config = {"parse_args": {arg: {"help": "..."}}}
        cli.add_cli_arguments(parser, config, {})
        nm = parser.parse_args(["..."])
        assert itx.one(nm.__dict__.values()) == "..."

    def test_fails_if_undefined_type_given(self):
        cli = CliConfig()
        config = {"parse_args": {"--new-param": {"type": "UnheardClass"}}}
        parser = argparse.ArgumentParser()
        with pytest.raises(ConfigError, match="could not be resolved"):
            cli.add_cli_arguments(parser, config, {})


def test_works_when_key_not_present():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    cli.add_cli_arguments(parser, {}, {})
    assert len(parser._actions) == 1


def test_convert_arg_to_builtin():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    new_args = {
        "--new-param": {
            "help": "Generic Help Message",
            "type": "int",
        }
    }
    cli.add_cli_arguments(parser, {"parse_args": new_args}, {})
    args = parser.parse_args(["--new-param", "12"])
    assert isinstance(args.new_param, int)


def test_path_works_as_builtin():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    new_args = {
        "--new-param": {
            "help": "Generic Help Message",
            "type": "Path",
        }
    }
    cli.add_cli_arguments(parser, {"parse_args": new_args}, {})
    args = parser.parse_args(["--new-param", "foo"])
    assert args.new_param == Path("foo")


def test_non_serialiable_type_raises_error():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    new_args = {
        "--new-param": {
            "help": "Generic Help Message",
            "type": "snakebids.utils.utils.BidsEntity",
        }
    }
    with pytest.raises(ConfigError, match="cannot be serialized into yaml"):
        cli.add_cli_arguments(parser, {"parse_args": new_args}, {})


def test_using_module_as_type_gives_error():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    new_args = {
        "--new-param": {
            "help": "Generic Help Message",
            "type": "snakebids.utils.utils",
        }
    }
    with pytest.raises(ConfigError, match="cannot be used as a type"):
        cli.add_cli_arguments(parser, {"parse_args": new_args}, {})


def test_using_class_method_as_type_gives_error():
    cli = CliConfig()
    parser = argparse.ArgumentParser()
    new_args = {
        "--new-param": {
            "help": "Generic Help Message",
            "type": "snakebids.utils.utils.BidsEntity.from_tag",
        }
    }
    with pytest.raises(ConfigError, match="could not be resolved"):
        cli.add_cli_arguments(parser, {"parse_args": new_args}, {})


class TestArgumentGroups:
    def _add(self, config: dict[str, Any]):
        parser = argparse.ArgumentParser()
        groups: dict[str, Any] = {}
        CliConfig().add_cli_arguments(parser, config, groups)
        return parser, groups

    def test_args_added_to_named_group(self):
        parser, groups = self._add(
            {
                "parse_args": {
                    "--foo": {"help": "foo help", "group": "MY GROUP"},
                    "--bar": {"action": "store_true", "group": "MY GROUP"},
                    "--baz": {"type": "int"},
                }
            }
        )
        assert set(groups) == {"MY GROUP"}
        assert {a.dest for a in groups["MY GROUP"]._group_actions} == {"foo", "bar"}
        assert "MY GROUP:" in parser.format_help()
        args = parser.parse_args(["--foo", "x", "--bar", "--baz", "12"])
        assert args.foo == "x"
        assert args.bar is True
        assert isinstance(args.baz, int)
        assert "group" not in vars(args)

    def test_existing_group_is_reused(self):
        parser = argparse.ArgumentParser()
        existing = parser.add_argument_group("BIDS FILTERS")
        groups = {"BIDS FILTERS": existing}
        CliConfig().add_cli_arguments(
            parser,
            {"parse_args": {"--foo": {"group": "BIDS FILTERS"}}},
            groups,
        )
        assert groups == {"BIDS FILTERS": existing}
        assert itx.one(existing._group_actions).dest == "foo"

    def test_group_descriptions_and_order(self):
        parser, groups = self._add(
            {
                "parse_args_groups": {
                    "SECOND": "Second group",
                    "FIRST": None,
                },
                "parse_args": {
                    "--a": {"group": "FIRST"},
                    "--b": {"group": "SECOND"},
                },
            }
        )
        assert list(groups) == ["SECOND", "FIRST"]
        assert groups["SECOND"].description == "Second group"
        assert groups["FIRST"].description is None
        help_text = parser.format_help()
        assert "Second group" in help_text
        assert help_text.index("SECOND:") < help_text.index("FIRST:")

    def test_groups_key_must_be_mapping(self):
        with pytest.raises(ConfigError, match="must be a mapping"):
            self._add({"parse_args_groups": ["FIRST"]})

    @pytest.mark.parametrize("group", [None, "MY GROUP"])
    def test_mutually_exclusive_args(self, group: str | None):
        grp = {} if group is None else {"group": group}
        parser, _ = self._add(
            {
                "parse_args": {
                    "--fast": {
                        "action": "store_true",
                        "mutually_exclusive": "speed",
                        **grp,
                    },
                    "--slow": {
                        "action": "store_true",
                        "mutually_exclusive": "speed",
                        **grp,
                    },
                    "--other": {"action": "store_true", **grp},
                }
            }
        )
        assert parser.parse_args(["--fast", "--other"]).fast is True
        with pytest.raises(SystemExit):
            parser.parse_args(["--fast", "--slow"])

    def test_same_mutex_label_in_different_groups_is_independent(self):
        parser, _ = self._add(
            {
                "parse_args": {
                    "--a": {
                        "action": "store_true",
                        "group": "G1",
                        "mutually_exclusive": "x",
                    },
                    "--b": {
                        "action": "store_true",
                        "group": "G2",
                        "mutually_exclusive": "x",
                    },
                }
            }
        )
        args = parser.parse_args(["--a", "--b"])
        assert args.a
        assert args.b

    def test_config_not_mutated(self):
        arg = {"type": "int", "group": "G", "mutually_exclusive": "m"}
        self._add({"parse_args": {"--a": arg}})
        assert arg == {"type": "int", "group": "G", "mutually_exclusive": "m"}


def test_groups_shared_with_other_plugins_via_bidsapp():
    app = bidsapp.app(
        [CliConfig(), BidsArgs(argument_group="BIDS ARGS")],
        config={
            "parse_args_groups": {"OPTIONS A": "Description of A"},
            "parse_args": {
                "--foo": {"group": "OPTIONS A"},
                "--bar": {"group": "BIDS ARGS"},
            },
        },
    )
    app.build_parser()
    assert itx.one(app.argument_groups["OPTIONS A"]._group_actions).dest == "foo"
    assert "bar" in {a.dest for a in app.argument_groups["BIDS ARGS"]._group_actions}
    assert "bids_dir" in {
        a.dest for a in app.argument_groups["BIDS ARGS"]._group_actions
    }
    app.parse_args(["in", "out", "participant", "--foo", "1", "--bar", "2"])
    assert app.config["foo"] == "1"
    assert app.config["bar"] == "2"
