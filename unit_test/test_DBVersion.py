import unittest
from unittest.mock import Mock, patch

import requests

from EMICSS.DBVersion import Version


class TestRfamVersion(unittest.TestCase):
    def setUp(self):
        # Isolate the Rfam lookup from the other database requests in __init__.
        self.version = Version.__new__(Version)

    @patch("EMICSS.DBVersion.requests.get")
    def test_request_failures_fall_back_to_unknown_version(self, get):
        for error in (
            requests.exceptions.ConnectionError("Connection refused"),
            requests.exceptions.ConnectTimeout("Connection timed out"),
            requests.exceptions.ReadTimeout("Read timed out"),
            requests.exceptions.SSLError("Certificate error"),
        ):
            with self.subTest(error=type(error).__name__):
                get.side_effect = error
                with self.assertLogs("EMICSS.DBVersion", level="WARNING"):
                    self.assertIsNone(self.version._Version__find_rfam_version())

    @patch("EMICSS.DBVersion.requests.get")
    def test_successful_lookup(self, get):
        get.return_value = Mock(status_code=200, content=b"Release 15.0", text="Release 15.0")
        self.assertEqual(self.version._Version__find_rfam_version(), "15.0")

    @patch("EMICSS.DBVersion.requests.get")
    def test_unavailable_or_unparseable_response(self, get):
        for status, body in ((503, "Unavailable"), (200, ""), (200, "No release here")):
            with self.subTest(status=status, body=body):
                get.return_value = Mock(status_code=status, content=body.encode(), text=body)
                self.assertIsNone(self.version._Version__find_rfam_version())
