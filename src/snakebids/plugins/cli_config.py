from __future__ import annotations

import argparse
import importlib
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

import attrs

from snakebids import bidsapp
from snakebids.bidsapp.args import ArgumentGroups
from snakebids.exceptions import ConfigError
from snakebids.io.yaml import get_yaml_io

if TYPE_CHECKING:
    from argparse import _ActionsContainer


def _make_underscore_dash_aliases(name: str) -> set[str]:
    """Generate --dash-arg aliases for --dash_args and vice versa.

    If no dashes or underscores are in the argument name, a tuple containing just the
    original arg name will be returned

    Parameters
    ----------
    name : str
        Argument to generate conversion for

    Returns
    -------
    set of strings
        Converted args
    """
    if match := re.match(r"^--(.+)$", name):
        name_part = match.group(1)
        return {
            name,
            re.sub(r"\_", "-", name),
            f"--{re.sub(r'-', '_', name_part)}",
        }
    return {name}


def _find_type(name: str, *, yamlsafe: bool = True) -> type[Any]:
    if name == "Path":
        return Path
    *module_name, obj_name = name.split(".") if "." in name else ("builtins", name)
    try:
        type_ = getattr(importlib.import_module(".".join(module_name)), obj_name)
    except (ImportError, AttributeError) as err:
        msg = f"{name} could not be resolved"
        raise ConfigError(msg) from err
    if not callable(type_):
        msg = f"{name} cannot be used as a type"
        raise ConfigError(msg)
    if yamlsafe and type_ not in get_yaml_io().representer.yaml_representers:
        msg = f"{name} cannot be serialized into yaml"
        raise ConfigError(msg)
    return cast("type[Any]", type_)


@attrs.define
class CliConfig:
    """Configure CLI arguments directly in config.

    Arguments are provided in config in a dictionary stored under ``cli_key``. Each
    entry maps the name of the argument to a set of valid arguments for
    :meth:`~argparse.ArgumentParser.add_argument()`.

    This plugin will attempt to be the first to add arguments, and thus can be used
    to override arguments from other compatible plugins, such as
    :class:`~snakebids.plugins.bidsargs.BidsArgs`

    Parameters
    ----------
    cli_key
        Key of dict containing arguments
    groups_key
        Key of dict mapping argument group titles to descriptions

    Example
    -------

    .. code-block:: yaml

        parse_args:
            --tunable-parameter:
                help: |
                    A parameter important to the analysis that you can be set from the
                    commandline. If not set, a sensible default will be used
                default: 5
                type: float
            --alternate-mode:
                help: |
                    A flag activating a secondary feature of the workflow
                action: store_true
            --derivatives:
                help: |
                    An alternate help message for --derivatives, which will override
                    the help message from argument given by ``BidsArgs``. Note that we
                    must again specify the ``nargs`` and ``type`` for the param
                type: Path
                nargs: "*"

    Arguments may be organized into titled sections of the ``--help`` output using
    the ``group`` key, which is not passed on to
    :meth:`~argparse.ArgumentParser.add_argument()`. Groups are created the first
    time they are referenced. If the title matches a group created by another plugin
    (e.g. ``BIDS FILTERS``), the argument is added to that existing group.

    Arguments within the same ``group`` sharing a ``mutually_exclusive`` label are
    placed into a :meth:`mutually exclusive group
    <argparse.ArgumentParser.add_mutually_exclusive_group>`, so only one of them may
    be given on the command line.

    Optional descriptions for groups may be provided as a mapping under
    ``groups_key``. Groups listed there are created in the order given, which sets
    their order in the ``--help`` output.

    .. code-block:: yaml

        parse_args_groups:
            REGISTRATION: Options controlling registration to the template

        parse_args:
            --template:
                help: Template to register to
                default: MNI152NLin2009cAsym
                group: REGISTRATION
            --fast-reg:
                help: Use a fast, low-accuracy registration
                action: store_true
                group: REGISTRATION
                mutually_exclusive: reg-speed
            --slow-reg:
                help: Use a slow, high-accuracy registration
                action: store_true
                group: REGISTRATION
                mutually_exclusive: reg-speed
            --smoothing-fwhm:
                help: Smoothing kernel size, in mm
                type: float
                group: PREPROCESSING
    """

    cli_key: str = "parse_args"
    groups_key: str = "parse_args_groups"

    def __eq__(self, other: Any):
        return isinstance(other, self.__class__)

    @bidsapp.hookimpl(tryfirst=True)
    def add_cli_arguments(
        self,
        parser: argparse.ArgumentParser,
        config: dict[str, Any],
        argument_groups: ArgumentGroups,
    ):
        """Add arguments from config."""

        def get_group(title: str) -> _ActionsContainer:
            if title not in argument_groups:
                argument_groups[title] = parser.add_argument_group(title)
            return argument_groups[title]

        group_descriptions: dict[str, Any] = config.get(self.groups_key) or {}
        if not isinstance(group_descriptions, dict):  # type: ignore[reportUnnecessaryIsInstance]
            msg = (
                f"'{self.groups_key}' must be a mapping of argument group titles to "
                "descriptions"
            )
            raise ConfigError(msg)
        for title, description in group_descriptions.items():
            group = get_group(str(title))
            if description is not None:
                group.description = str(description)  # type: ignore[attr-defined]

        if (parse_args := config.get(self.cli_key)) is None:
            return

        mutex_groups: dict[tuple[str | None, str], _ActionsContainer] = {}

        # update the parser with config options
        for name, arg in parse_args.items():
            arg_dict = dict(arg)
            group_title = arg_dict.pop("group", None)
            mutex_label = arg_dict.pop("mutually_exclusive", None)

            # Convert type annotations from strings to class types
            # We first check that the type annotation is, in fact,
            # a str to allow the edge case where it's already
            # been converted
            if "type" in arg_dict:
                arg_dict["type"] = _find_type(str(arg_dict["type"]))

            container: _ActionsContainer = (
                parser if group_title is None else get_group(str(group_title))
            )
            if mutex_label is not None:
                key = (group_title, str(mutex_label))
                if key not in mutex_groups:
                    mutex_groups[key] = container.add_mutually_exclusive_group()
                container = mutex_groups[key]

            container.add_argument(
                *_make_underscore_dash_aliases(name),
                **arg_dict,  # type: ignore
            )
