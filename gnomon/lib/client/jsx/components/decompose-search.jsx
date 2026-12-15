import React, { useState, useCallback } from 'react';
import {selectUser} from 'etna-js/selectors/user-selector';
import {useReduxState} from 'etna-js/hooks/useReduxState';
import { makeStyles } from '@material-ui/core/styles';
import Grid from '@material-ui/core/Grid';
import Button from '@material-ui/core/Button';
import TextField from '@material-ui/core/TextField';
import SearchIcon from '@material-ui/icons/Search';
import InputAdornment from '@material-ui/core/InputAdornment';

const useStyles = makeStyles((theme) => ({
  text: {
    paddingLeft: '25px',
    fontFamily: 'monospaced',
    '& input::placeholder': {
      fontFamily: 'Open Sans, sans-serif',
    }
  }
}));

const DecomposeSearch = ({projectName}) => {
  const classes = useStyles();

  const [identifier, setIdentifier] = useState('');

  const onEnterIdentifier = useCallback(e => {
    if (e.key == 'Enter') {
      window.location.href = `/${projectName}/identify/${identifier}`;
    }
  }, [identifier]);

  return <Grid>
    <TextField variant='outlined'
      size="small"
      InputProps={{
          startAdornment: (
            <InputAdornment position="start">
              <SearchIcon fontSize="small"/>
            </InputAdornment>
          ),
        }}
      onKeyPress={onEnterIdentifier}
      className={classes.text}
      placeholder='Enter an identifier'
      value={identifier}
      onChange={(e) => setIdentifier(e.target.value)}
    />
  </Grid>
};

export default DecomposeSearch;
